#!/usr/bin/env python3
"""Compare the example's runs with WRF-Chem: free-run time series, reset-run scores, gas-plus-particle totals.

  compare.py <build dir> [<runs> <output>]

Reads the runs in <runs> (default runs; a name or path relative to <build>, or an absolute path: runs-xla holds the
XLA compiler's runs, runs-julia the Julia runtime's) (end_<K>.npz, the chemistry state at the end of step K in
WRF-Chem's units), WRF-Chem's one-minute history (frame K is WRF-Chem's chemistry state at the end of step K) and the
compact forcing (air mass per layer). Writes CSV tables and a text report to <output> (default compare, relative to
<build> in the same way) and prints the report.

1. Free runs (our chemistry state carried from step to step, with WRF-Chem's meteorology and between-step increments):
   key gases (ppbv) and aerosol mass (ug per kg of dry air, by species and section), at the surface (level 1) and
   over the column (air-mass weighted: column-mean mixing ratio for gases, burden in ug m-2 for aerosol), ours
   against WRF-Chem at every history time. The relative error is (ours - WRF-Chem) / max(|WRF-Chem|, 1e-3 x the
   largest |WRF-Chem| of that series).
2. Reset runs (each step from WRF-Chem's start, scored against WRF-Chem's change over that step): the column error
   in units of WRF-Chem's own one-step change G (validation/wrfchem-column/multistep/metrics.py), the step mean with
   95% moving-block bootstrap intervals, over all steps and per hour.
3. Gas-plus-particle totals: ammonia + ammonium, nitric acid + nitrate, sulfuric acid + sulfate, hydrogen chloride +
   chloride, in the free runs (relative error) and the reset runs (units of G).
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
VAL = HERE.parents[1] / "validation/wrfchem-column/multistep"
sys.path.insert(0, str(VAL))
import compare as cp  # noqa: E402
import metrics as mt  # noqa: E402
import stepdata as sd  # noqa: E402
from msrun import case_mw  # noqa: E402

STEPS = 430
FAN = sd.FAN                      # mol of dry air per kg
GASES = ["O3", "NO", "NO2", "HNO3", "NH3", "H2SO4", "HCl", "SO2", "CO", "HCHO", "H2O2", "PAN", "OH", "ISOP"]
GAS_NAMES = {"O3": "ozone", "NO": "nitric oxide", "NO2": "nitrogen dioxide", "HNO3": "nitric acid",
             "NH3": "ammonia", "H2SO4": "sulfuric acid", "HCl": "hydrogen chloride", "SO2": "sulfur dioxide",
             "CO": "carbon monoxide", "HCHO": "formaldehyde", "H2O2": "hydrogen peroxide",
             "PAN": "peroxyacetyl nitrate", "OH": "hydroxyl", "ISOP": "isoprene"}
COMPS = ["SO4", "NO3", "Cl", "CO3", "NH4", "Na", "Ca", "OIN", "OC", "BC"]
COMP_NAMES = {"SO4": "sulfate", "NO3": "nitrate", "Cl": "chloride", "CO3": "carbonate", "NH4": "ammonium",
              "Na": "sodium", "Ca": "calcium", "OIN": "other inorganic", "OC": "organic carbon", "BC": "black carbon",
              "H2O": "aerosol water"}
TOTALS = {"TNH": ("NH3", "NH4", "ammonia + ammonium"), "TNO3": ("HNO3", "NO3", "nitric acid + nitrate"),
          "TSO4": ("H2SO4", "SO4", "sulfuric acid + sulfate"), "TCl": ("HCl", "Cl", "hydrogen chloride + chloride")}
GAS_MW = {"NH3": 17.03, "HNO3": 63.01, "H2SO4": 98.08, "HCl": 36.46}   # g/mol, to put gases in ug/kg for totals
RUN_LABEL = {"free-wrf-chem": "free, WRF-Chem rule", "free-tolerance": "free, tolerance",
             "reset-wrf-chem": "reset, WRF-Chem rule", "reset-tolerance": "reset, tolerance"}
REPORT_TIMES = [1, 2, 3, 30, 60, 120, 180, 240, 300, 360, 420, 430]


def rel(o, w):
    w = np.asarray(w, float)
    floor = 1e-3 * np.max(np.abs(w)) if np.any(w) else 1.0
    return (np.asarray(o, float) - w) / np.maximum(np.abs(w), floor)


class Wrf:
    """WRF-Chem's end-of-step state from the one-minute history, in the run files' units."""

    def __init__(self, mw):
        self.mw = mw
        self.h = sd.wrf()

    def state(self, K):
        v = self.h.variables
        col = lambda n: np.asarray(v[n][K, :, 0, 0], dtype=float)
        gas = {g: col(c) for g, c in sd.KPP2CHEM.items() if c in v}
        r = np.zeros((col("o3").size, 8, 10))
        n = np.zeros((r.shape[0], 8))
        water = np.zeros((r.shape[0], 8))
        for b in range(8):
            for c, cn in enumerate(sd.COMPS):
                r[:, b, c] = col(f"{cn}_a{b + 1:02d}") / (FAN * 1e6 * self.mw[c])
            n[:, b] = col(f"num_a{b + 1:02d}") / FAN
            water[:, b] = col(f"water_a{b + 1:02d}") / (FAN * 1e6 * 18.016)
        return {"gas": gas, "r": r, "n": n, "water": water}


def ours(outdir, K):
    f = Path(outdir) / f"end_{K}.npz"
    if not f.exists():
        return None
    z = np.load(f)
    out = {"gas": {k[4:]: z[k] for k in z.files if k.startswith("gas_")}, "r": z["r"], "n": z["n"]}
    if "water" in z.files:
        out["water"] = z["water"]
    return out


def series_values(st, mw, m):
    """{(quantity, where): value} for one state: gases ppbv, aerosol ug/kg (surface) and ug/m2 (column burden)."""
    out = {}
    msum = m.sum()
    for g in GASES:
        x = np.asarray(st["gas"][g]) * 1e3
        out[(g, "surface")] = x[0]
        out[(g, "column")] = np.sum(x * m) / msum
    ug = st["r"] * (FAN * 1e6) * np.asarray(mw)[None, None, :]       # [lev, sec, comp] ug/kg
    for c, cn in enumerate(COMPS):
        for s in range(8):
            out[(f"{cn}_s{s + 1}", "surface")] = ug[0, s, c]
            out[(f"{cn}_s{s + 1}", "column")] = np.sum(ug[:, s, c] * m)
        out[(cn, "surface")] = ug[0, :, c].sum()
        out[(cn, "column")] = np.sum(ug[:, :, c].sum(1) * m)
    dry = ug.sum(2)
    for s in range(8):
        out[(f"dry_s{s + 1}", "surface")] = dry[0, s]
        out[(f"dry_s{s + 1}", "column")] = np.sum(dry[:, s] * m)
    out[("dry", "surface")] = dry[0].sum()
    out[("dry", "column")] = np.sum(dry.sum(1) * m)
    if "water" in st:
        h2o = st["water"] * (FAN * 1e6 * 18.016)
        out[("H2O", "surface")] = h2o[0].sum()
        out[("H2O", "column")] = np.sum(h2o.sum(1) * m)
    for t, (g, a, _) in TOTALS.items():   # gas + particle, both in ug/kg of the particle's ion
        c = COMPS.index(a)
        gas_ug = np.asarray(st["gas"][g]) * 1e-6 * FAN * 1e6 * mw[c]   # the gas as moles of the ion, in ug/kg
        tot = gas_ug + ug[:, :, c].sum(1)
        out[(t, "surface")] = tot[0]
        out[(t, "column")] = np.sum(tot * m)
    return out


def free_series(runs, run, mw, wrf, m):
    rows = []
    for K in range(1, STEPS + 1):
        o = ours(runs / run, K)
        if o is None:
            continue
        w = wrf.state(K)
        so, sw = series_values(o, mw, m[K]), series_values(w, mw, m[K])
        for key in so:
            if key in sw:
                rows.append((K, key[0], key[1], so[key], sw[key]))
    return rows


def per_minute(x):
    """Median |relative change from one minute to the next| over the last hour."""
    return np.median(np.abs(np.diff(x[-61:])) / np.abs(x[-60:]))


def free_report(rows, run, lines):
    if not rows:
        return
    by = {}
    for K, q, where, o, w in rows:
        by.setdefault((q, where), []).append((K, o, w))
    times = sorted({K for K, *_ in rows})
    lines.append(f"\n## {RUN_LABEL[run]}: {len(times)} steps ({times[0]}-{times[-1]})\n")
    show = [t for t in REPORT_TIMES if t in times]
    for title, qs in (("Gases (ppbv)", GASES), ("Aerosol by species (surface ug/kg, column ug/m2)",
                      COMPS + ["H2O", "dry"]),
                      ("Dry aerosol by section", [f"dry_s{s}" for s in range(1, 9)]),
                      ("Gas plus particle totals (as the particle ion: surface ug/kg, column ug/m2)", list(TOTALS))):
        lines.append(f"\n{title}: relative error (ours - WRF-Chem)/WRF-Chem at minutes {', '.join(map(str, show))};"
                     " largest |relative error| over the run; WRF-Chem at the end\n")
        for where in ("surface", "column"):
            lines.append(f"  {where}")
            for q in qs:
                if (q, where) not in by:
                    continue
                d = sorted(by[(q, where)])
                K = np.array([x[0] for x in d]); o = np.array([x[1] for x in d]); w = np.array([x[2] for x in d])
                e = rel(o, w)
                at = {k: v for k, v in zip(K, e)}
                name = GAS_NAMES.get(q) or COMP_NAMES.get(q) or (TOTALS[q][2] if q in TOTALS else q)
                cells = " ".join(f"{at[t]:+.1e}" for t in show)
                i = int(np.argmax(np.abs(e)))
                lines.append(f"    {name:34s} {cells} | max {abs(e[i]):.1e} (min {K[i]}) | WRF {w[-1]:.4g}")
    # The gas-particle split moves from one minute to the next in WRF-Chem's history; a one-minute value is a sample.
    lines.append("\nColumn burdens from minute to minute, last hour: median |relative change per minute| of WRF-Chem"
                 " and ours; range of the relative error over the last 30 minutes; relative error of the 15-minute"
                 " means at the end\n")
    for q in ("NO3", "NH4"):
        if (q, "column") not in by:
            continue
        d = sorted(by[(q, "column")])
        o = np.array([x[1] for x in d])
        w = np.array([x[2] for x in d])
        e = rel(o, w)
        lines.append(f"    {COMP_NAMES[q]:34s} change per minute WRF {per_minute(w):.1e} ours {per_minute(o):.1e}"
                     f" | error over the last 30 minutes {e[-30:].min():+.1e} to {e[-30:].max():+.1e} | 15-minute means"
                     f" {o[-15:].mean() / w[-15:].mean() - 1:+.1e}")


def reset_report(case, outdir, run, mw, lines, out):
    S = mt.series(outdir, mw)
    if not S:
        return
    for K, (o, r, s, m) in S.items():   # sulfuric acid + sulfate (metrics.py has the other three totals)
        for x in (o, r, s):
            x["TSO4"] = x["H2SO4"] + x["SO4"]
    ks = sorted(S)
    lines.append(f"\n## {RUN_LABEL[run]}: {len(ks)} steps ({ks[0]}-{ks[-1]})\n")
    lines.append("Column error in units of WRF-Chem's one-step change G: mean signed and mean summed-absolute "
                 "(per level) error over the steps [95% moving-block bootstrap interval], and the mean absolute error "
                 "per hour (steps 1-60, 61-120, ...)\n")
    hours = [(a, min(a + 59, STEPS)) for a in range(1, STEPS + 1, 60)]
    lines.append(f"  {'quantity':10s} {'signed':>34s} {'absolute':>34s}  " + " ".join(f"{a:>3d}-{b:<3d}" for a, b in hours))
    for v in mt.VARS + ["TSO4"]:
        e = mt.step_errors(S, v)
        if not len(e):
            continue
        per = []
        for a, b in hours:
            sel = (e[:, 0] >= a) & (e[:, 0] <= b)
            per.append(f"{np.mean(e[sel, 2]):7.1e}" if sel.any() else "      -")
        lines.append(f"  {v:10s} {mt.fmt_ci(e[:, 1], mt.BLOCK):>34s} {mt.fmt_ci(e[:, 2], mt.BLOCK):>34s}  "
                     + " ".join(per))
    with open(out / f"{run}-steps.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["step", "quantity", "signed", "absolute"])
        for v in mt.VARS + ["TSO4"]:
            for K, sg, ab in mt.step_errors(S, v):
                wr.writerow([int(K), v, sg, ab])


def main():
    build = Path(sys.argv[1]).resolve()
    runs = (build / (sys.argv[2] if len(sys.argv) > 2 else "runs")).resolve()
    out = (build / (sys.argv[3] if len(sys.argv) > 3 else "compare")).resolve()
    out.mkdir(parents=True, exist_ok=True)
    mw = case_mw(build / "cases/wrf-chem")
    wrf = Wrf(mw)
    m = {K: cp.air_mass(K) for K in range(1, STEPS + 1)}
    lines = ["# Single-column WRF-Chem chem_opt 170 comparison", "",
             "# 1. Free runs against WRF-Chem's history"]
    for run in ("free-wrf-chem", "free-tolerance"):
        if not (runs / run).is_dir():
            continue
        rows = free_series(runs, run, mw, wrf, m)
        with open(out / f"{run}.csv", "w", newline="") as f:
            wr = csv.writer(f)
            wr.writerow(["minute", "quantity", "where", "ours", "wrf_chem"])
            wr.writerows(rows)
        free_report(rows, run, lines)
        neg = runs / run / "negatives.json"
        if neg.exists():
            n = json.load(open(neg))["negatives"]
            st = sum(1 for x in n.values() if x.get("count"))
            en = sum(1 for x in n.values() if x.get("end", {}).get("count"))
            lines.append(f"\n  negatives: {st} steps start with a negative value (our end state plus WRF-Chem's "
                         f"between-step increment), {en} end with one")
    lines += ["", "# 2-3. Reset runs: each step from WRF-Chem's start, against WRF-Chem's change over the step"]
    for run, kind in (("reset-wrf-chem", "wrf-chem"), ("reset-tolerance", "tolerance")):
        if (runs / run).is_dir():
            reset_report(build / "cases" / kind, runs / run, run, case_mw(build / "cases" / kind), lines, out)
    text = "\n".join(lines) + "\n"
    (out / "report.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
