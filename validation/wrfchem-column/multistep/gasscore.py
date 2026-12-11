#!/usr/bin/env python3
"""Score every CBM-Z gas of a multi-step run against WRF-Chem's end-of-chemistry state (metrics.py's metric,
extended from the four gases MOSAIC exchanges to all 64 gases WRF-Chem carries in chem).

  gasscore.py <case> <outdir> [--steps K0-K1] [--csv out.csv]

Per gas and step, with m the layer air mass and r the WRF end state, s WRF's chemistry start state:
  column   signed = sum (ours - r) m / G,  abs = sum |ours - r| m / G,   G = sum |r - s| m (WRF's own step change)
  level 1  signed and abs of level 1 alone in units of level 1's |r - s|
  upper    abs over levels 2-59 in units of their own G
  relative column relative error sum (ours - r) m / sum r m, and the largest per-level |ours - r| / |r|
           (per-level floor 1e-3 of the column's max |r|)
  noise    G over the column's single-precision spacing sum ulp32(r) m: WRF's chem is real*4, so a gas whose
           step change is a few ulps has a step change that is rounding, and its "units of G" error means little
Each is averaged over the steps with a 95% moving-block bootstrap interval (metrics.boot_ci, blocks of 5).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare as cp  # noqa: E402
import metrics as mt  # noqa: E402
import stepdata as sd  # noqa: E402
from msrun import case_mw  # noqa: E402
import wrfchem_paths as P  # noqa: E402

NAMES = {"O3": "ozone", "NO": "nitric oxide", "NO2": "nitrogen dioxide", "NO3": "nitrate radical",
         "N2O5": "dinitrogen pentoxide", "HONO": "nitrous acid", "HNO4": "pernitric acid", "HNO3": "nitric acid",
         "OH": "hydroxyl", "HO2": "hydroperoxyl", "H2O2": "hydrogen peroxide", "CO": "carbon monoxide",
         "CH4": "methane", "SO2": "sulfur dioxide", "H2SO4": "sulfuric acid", "HCHO": "formaldehyde",
         "ALD2": "acetaldehyde (lumped higher aldehydes)", "PAN": "peroxyacetyl nitrate", "C2O3": "acetylperoxy",
         "CH3O2": "methylperoxy", "ETHP": "ethylperoxy", "CH3OOH": "methyl hydroperoxide",
         "ETHOOH": "ethyl hydroperoxide", "ROOH": "lumped organic hydroperoxides", "RO2": "lumped peroxy (RO2)",
         "XO2": "NO-to-NO2 operator (XO2)", "TO2": "toluene-OH peroxy", "ISOP": "isoprene", "ONIT": "organic nitrates",
         "HCOOH": "formic acid", "RCOOH": "higher organic acids", "PAR": "paraffin carbon", "AONE": "acetone/ketones",
         "MGLY": "methylglyoxal", "C2H4": "ethene", "C2H6": "ethane", "OLET": "terminal olefins",
         "OLEI": "internal olefins", "TOL": "toluene", "XYL": "xylene", "CRES": "cresol", "CRO": "cresol-derived radical",
         "OPEN": "aromatic ring-opening products", "ANO2": "acetone peroxy", "NAP": "nitroalkyl peroxy",
         "XPAR": "PAR loss operator (XPAR)", "ISOPRD": "isoprene products", "ISOPP": "isoprene-OH peroxy",
         "ISOPN": "isoprene-NO3 peroxy", "ISOPO2": "isoprene-O3 peroxy", "CH3OH": "methanol", "ANOL": "ethanol",
         "NH3": "ammonia", "HCl": "hydrogen chloride"}


def ulp32(x):
    x = np.abs(np.asarray(x, np.float32))
    return np.spacing(np.maximum(x, np.float32(1e-38))).astype(float)


def load(outdir, K):
    f = Path(outdir) / f"end_{K}.npz"
    if not f.exists():
        return None
    z = np.load(f)
    return {k[4:]: z[k] for k in z.files if k.startswith("gas_")}


def score(case, outdir, steps):
    mw = case_mw(case)
    rows = {}
    for K in steps:
        o = load(outdir, K)
        if o is None:
            continue
        we, ws = sd.wrf_state(K, "end", mw)["gas"], sd.wrf_state(K, "start", mw)["gas"]
        m = cp.air_mass(K)
        for g in we:
            a, r, s = np.asarray(o[g], float), np.asarray(we[g], float), np.asarray(ws[g], float)
            d = np.abs(r - s)
            G = np.sum(d * m)
            Gu = np.sum(d[1:] * m[1:])
            fl = 1e-3 * np.max(np.abs(r))
            rel = (a - r) / np.maximum(np.abs(r), max(fl, 1e-300))
            with np.errstate(divide="ignore", invalid="ignore"):
                rows.setdefault(g, []).append(dict(
                    K=K, signed=np.sum((a - r) * m) / G, abs=np.sum(np.abs(a - r) * m) / G,
                    l1s=(a[0] - r[0]) / d[0], l1a=abs(a[0] - r[0]) / d[0],
                    upa=np.sum(np.abs(a[1:] - r[1:]) * m[1:]) / Gu,
                    colrel=np.sum((a - r) * m) / np.sum(r * m), l1rel=rel[0], maxrel=np.max(np.abs(rel)),
                    worstlev=int(np.argmax(np.abs(a - r) / np.maximum(d, 1e-300))) + 1,
                    noise=G / np.sum(ulp32(r) * m), relchange=G / np.sum(np.abs(r) * m)))
    return rows


def summarize(rows):
    out = []
    for g, rs in rows.items():
        def col(k):
            return np.array([x[k] for x in rs], float)
        rec = {"gas": g, "n": len(rs)}
        for k in ("signed", "abs", "l1s", "l1a", "upa", "colrel", "l1rel", "maxrel", "noise", "relchange"):
            x = col(k)
            x = x[np.isfinite(x)]
            rec[k] = (np.mean(x),) + tuple(mt.boot_ci(x, mt.BLOCK)) if len(x) else (np.nan, np.nan, np.nan)
        wl = np.bincount(col("worstlev").astype(int)).argmax()
        rec["worstlev"] = int(wl)
        out.append(rec)
    return sorted(out, key=lambda r: -r["abs"][0] if np.isfinite(r["abs"][0]) else 0)


def ci(t, sign=True):
    return f"{mt.f3(t[0], sign)} [{mt.f3(t[1], sign)}, {mt.f3(t[2], sign)}]"


def main():
    a = sys.argv[1:]
    steps = range(364, 414)
    csv = None
    if "--steps" in a:
        i = a.index("--steps"); k0, k1 = map(int, a[i + 1].split("-")); steps = range(k0, k1 + 1); del a[i:i + 2]
    if "--csv" in a:
        i = a.index("--csv"); csv = a[i + 1]; del a[i:i + 2]
    case, od = P.case(a[0]), a[1]
    S = summarize(score(case, od, steps))
    print("gas | name | n | column abs / G | column signed / G | level 1 abs | level 1 signed | levels 2-59 abs | "
          "column rel err | level 1 rel err | max level |rel err| | most-often-worst level | G / sp spacing | G / column")
    for r in S:
        print(" | ".join([r["gas"], NAMES.get(r["gas"], ""), str(r["n"]), ci(r["abs"], False), ci(r["signed"]),
                          ci(r["l1a"], False), ci(r["l1s"]), ci(r["upa"], False), f"{r['colrel'][0]:+.2e}",
                          f"{r['l1rel'][0]:+.2e}", f"{r['maxrel'][0]:.2e}", str(r["worstlev"]),
                          f"{r['noise'][0]:.3g}", f"{r['relchange'][0]:.2e}"]))
    if csv:
        import csv as C
        with open(csv, "w", newline="") as f:
            w = C.writer(f)
            w.writerow(["gas", "n"] + [f"{k}_{s}" for k in ("abs", "signed", "l1a", "l1s", "upa", "colrel", "l1rel", "maxrel", "noise", "relchange") for s in ("mean", "lo", "hi")] + ["worstlev"])
            for r in S:
                w.writerow([r["gas"], r["n"]] + [x for k in ("abs", "signed", "l1a", "l1s", "upa", "colrel", "l1rel", "maxrel", "noise", "relchange") for x in r[k]] + [r["worstlev"]])


if __name__ == "__main__":
    main()
