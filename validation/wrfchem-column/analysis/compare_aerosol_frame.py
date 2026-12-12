#!/usr/bin/env python3
"""Compare a whole chemistry step with the aerosol as state against WRF-Chem's next wrfout frame (2026-12-02).

usage: compare_aerosol_frame.py <run.json> <case dir> [--levels 15]

The case is make_aerosol_case.py --start frame: frame_ref.json holds the gases (ppmv, conv) and the
aerosol (r, n per section, mol/mol and 1/mol) at frames S and S+1. Reported, separately for the
lowest --levels levels (where the missing vertical mixing, EqWeFiC issue #7, dominates) and above:
- HNO3, HCl, NH3, H2SO4: the step's change against WRF's, relative error max and median;
- each component (so4, no3, cl, nh4) of each section: the relative error of the step's change in r
  against WRF's (levels where WRF's change exceeds 1e-6 of r), max and median, and of the end state.
"""
import argparse, json
import numpy as np

COMPS = ["so4", "no3", "cl", "co3", "nh4", "na", "ca", "oin", "oc", "bc"]
ap = argparse.ArgumentParser()
ap.add_argument("run"); ap.add_argument("case"); ap.add_argument("--levels", type=int, default=15)
a = ap.parse_args()
run = json.load(open(a.run)); ref = json.load(open(f"{a.case}/frame_ref.json")); st = run["states"]
L = a.levels

def stat(x):
    x = x[np.isfinite(x)]
    return (np.max(x), np.median(x), x.size) if x.size else (np.nan, np.nan, 0)

for lo, hi, lab in [(0, L, f"levels 1-{L}"), (L, None, f"levels {L+1}-59")]:
    print(f"== {lab}")
    for g in ["H2SO4", "HNO3", "HCl", "NH3"]:
        r = ref["species"][g]; conv = np.array(r["conv"])
        e = np.array(st[f"CBMZColumn.{g}"][-1]) / conv
        s0 = np.array(r["ppmv_start"]); s1 = np.array(r["ppmv_next"])
        dw = (s1 - s0)[lo:hi]; dr = (e - s0)[lo:hi]
        ok = np.abs(dw) > 1e-6 * np.maximum(np.abs(s1[lo:hi]), 1e-30)
        c = stat(np.abs(dr[ok] - dw[ok]) / np.abs(dw[ok]))
        se = stat(np.abs(e - s1)[lo:hi] / np.maximum(np.abs(s1[lo:hi]), 1e-30))
        print(f"  {g:6s} change rel err max {c[0]:.2e} median {c[1]:.2e} ({c[2]} levels); end state max {se[0]:.2e} median {se[1]:.2e}")
    if "Aerosol.r" in st:
        nl = len(ref["species"]["HNO3"]["conv"])
        r0 = np.array(st["Aerosol.r"][0]).reshape(10, 8, nl).transpose(2, 1, 0)
        r1 = np.array(st["Aerosol.r"][-1]).reshape(10, 8, nl).transpose(2, 1, 0)
        w0 = np.array(ref["aerosol"]["start"]["r"]); w1 = np.array(ref["aerosol"]["next"]["r"])
        for ci in [0, 1, 2, 4]:
            cells = []
            for b in range(8):
                dw = (w1 - w0)[lo:hi, b, ci]; dr = (r1 - r0)[lo:hi, b, ci]
                ok = np.abs(dw) > 1e-6 * np.maximum(np.abs(w0[lo:hi, b, ci]), 1e-30)
                c = stat(np.abs(dr[ok] - dw[ok]) / np.abs(dw[ok]))
                cells.append(f"{c[1]:7.1e}")
            print(f"  {COMPS[ci]:4s} change rel err median per bin: " + " ".join(cells))
