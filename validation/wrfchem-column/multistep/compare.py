#!/usr/bin/env python3
"""Per-step comparison of multi-step runs with WRF-Chem's end-of-chemistry state.

  compare.py <case> <outdir> [<outdir2> ...] [--ref wrf|<outdir>] [--json out.json]

For every step K with end_K.npz in each outdir: per level, ours vs reference for gases NH3, HNO3,
HCl, H2SO4 (ppmv) and aerosol (summed over the 8 sections, mol/mol) sulfate, nitrate, ammonium,
chloride, water (if the run carries Aerosol.water_out), plus column totals weighted by air mass
(mol/mol x layer air mass, so a column total is an amount, here per unit area up to a constant).
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import stepdata as sd  # noqa: E402
from msrun import case_mw  # noqa: E402

GASES = ["NH3", "HNO3", "HCl", "H2SO4"]
AER = {"SO4": 0, "NO3": 1, "Cl": 2, "NH4": 4}


def air_mass(K):
    """Layer dry-air mass per unit area (kg/m2) ~ rho dz from the emissions dump."""
    e = sd.dump("emissions", K)
    return np.asarray(e["rho"], float) * np.asarray(e["dz8w"], float)


def load_end(outdir, K):
    f = Path(outdir) / f"end_{K}.npz"
    if not f.exists():
        return None
    z = np.load(f)
    d = {g: z[f"gas_{g}"] for g in GASES}
    for a, c in AER.items():
        d[a] = z["r"][:, :, c].sum(axis=1)
    if "water" in z.files:
        d["H2O_aer"] = z["water"].sum(axis=1)
    return d


def wrf_end(K, mw):
    s = sd.wrf_state(K, "end", mw)
    d = {g: s["gas"][g] for g in GASES}
    for a, c in AER.items():
        d[a] = s["r"][:, :, c].sum(axis=1)
    d["H2O_aer"] = s["water"].sum(axis=1)
    return d


def wrf_start(K, mw):
    s = sd.wrf_state(K, "start", mw)
    d = {g: s["gas"][g] for g in GASES}
    for a, c in AER.items():
        d[a] = s["r"][:, :, c].sum(axis=1)
    d["H2O_aer"] = s["water"].sum(axis=1)
    return d


def steps_of(outdir):
    return sorted(int(p.stem.split("_")[1]) for p in Path(outdir).glob("end_*.npz"))


def rel_err(a, b, floor):
    return (a - b) / np.maximum(np.abs(b), floor)


def main():
    args = sys.argv[1:]
    js = None
    if "--json" in args:
        i = args.index("--json"); js = args[i + 1]; del args[i:i + 2]
    ref = "wrf"
    if "--ref" in args:
        i = args.index("--ref"); ref = args[i + 1]; del args[i:i + 2]
    levs = [1, 5, 10, 15, 20]
    if "--levs" in args:
        i = args.index("--levs"); levs = [int(x) for x in args[i + 1].split(",")]; del args[i:i + 2]
    case, outs = args[0], args[1:]
    mw = case_mw(case)
    result = {}
    for od in outs:
        res = {}
        for K in steps_of(od):
            ours = load_end(od, K)
            refd = wrf_end(K, mw) if ref == "wrf" else load_end(ref, K)
            if refd is None:
                continue
            start = wrf_start(K, mw)
            m = air_mass(K)
            row = {}
            for v in ours:
                if v not in refd:
                    continue
                a, b = ours[v], refd[v]
                colA, colB = float(np.sum(a * m)), float(np.sum(b * m))
                colS = float(np.sum(start[v] * m))
                # relative error per level, floor at 1e-3 of the column's largest value
                fl = 1e-3 * np.max(np.abs(b))
                e = rel_err(a, b, fl)
                row[v] = {"col_ours": colA, "col_ref": colB, "col_start_wrf": colS,
                          "col_rel": (colA - colB) / abs(colB) if colB else float("nan"),
                          "lev_rel": {str(L): float(e[L - 1]) for L in levs},
                          "max_abs_rel": float(np.max(np.abs(e))),
                          "median_abs_rel": float(np.median(np.abs(e)))}
            res[K] = row
        result[od] = res
    if js:
        json.dump(result, open(js, "w"), indent=1)
    for od, res in result.items():
        print(f"== {od} (reference {ref})")
        vars_ = sorted({v for r in res.values() for v in r}, key=lambda v: (GASES + list(AER) + ["H2O_aer"]).index(v))
        for v in vars_:
            print(f"-- {v}: column relative error (ours - ref)/ref; per-level relative error at levels {levs}; median |rel| over levels")
            for K, r in res.items():
                x = r[v]
                print(f"  {K}: col {x['col_rel']:+.3e}  " + " ".join(f"L{L} {x['lev_rel'][str(L)]:+.2e}" for L in levs)
                      + f"  med {x['median_abs_rel']:.2e} max {x['max_abs_rel']:.2e}")


if __name__ == "__main__":
    main()
