#!/usr/bin/env python3
"""Compare a MOSAIC-only step (run_plan --json) with WRF-Chem's per-stage MOSAIC dump (2026-12-02).

usage: compare_mosaic_step.py <run.json> <case dir> [--ref rsub_therm|ms_rsub_aft|rsub_newnuc|rsub_coag] [--json out]

The case is make_aerosol_case.py --start mosaic-entry: mosaic_ref.json holds rsub at MOSAIC's entry
(rsub_in) and after each stage. The run starts at rsub_in. Reported:
- the four exchanging gases: the step's uptake (start - end, mol/mol) against WRF's, relative error
  per level (levels where WRF's uptake is below 1e-6 of the gas left out), max and median;
- each component (so4, no3, cl, nh4, and the others if they move) of each section: the relative
  error of the step's change in r against WRF's (where WRF's change is above 1e-6 of the bin's r)
  and of the end state, max and median over the levels;
- n (number), if the run moves it.
The runtime lays an array state out with the first index fastest.
"""
import argparse, json
import numpy as np

COMPS = ["so4", "no3", "cl", "co3", "nh4", "na", "ca", "oin", "oc", "bc"]
ap = argparse.ArgumentParser()
ap.add_argument("run"); ap.add_argument("case")
ap.add_argument("--ref", default="rsub_therm")
ap.add_argument("--json", default=None)
ap.add_argument("--levels", default=None, help="lo:hi, 1-based inclusive level range the statistics cover (default all)")
a = ap.parse_args()
run = json.load(open(a.run))
ref = json.load(open(f"{a.case}/mosaic_ref.json"))
conv = np.array(ref["conv"])
st = run["states"]
nl = len(conv)
out = {"ref": a.ref, "gases": {}, "comps": {}}
LO, HI = (0, nl) if a.levels is None else (int(a.levels.split(":")[0]) - 1, int(a.levels.split(":")[1]))
LV = np.zeros(nl, bool); LV[LO:HI] = True
print(f"levels {LO+1}-{HI}")

def stats(x):
    x = x[np.isfinite(x)]
    return (float(np.max(x)), float(np.median(x)), int(x.size)) if x.size else (np.nan, np.nan, 0)

print(f"reference: {a.ref}")
print(f"{'gas':6s} {'uptake rel err max':>18s} {'median':>9s} {'levels':>6s} | {'end-state rel err max':>21s} {'median':>9s} | uptake run/WRF column sum")
for g, v in ref[a.ref]["gas"].items():
    key = f"CBMZColumn.{g}"
    g0 = np.array(ref["rsub_in"]["gas"][g]); g1 = np.array(v)
    e = np.array(st[key][-1]) / (1e6 * conv)
    s0 = np.array(st[key][0]) / (1e6 * conv)
    up_w = g0 - g1; up_r = s0 - e
    ok = (np.abs(up_w) > 1e-6 * np.maximum(np.abs(g0), 1e-30)) & LV
    du = stats(np.abs(up_r[ok] - up_w[ok]) / np.abs(up_w[ok]))
    de = stats((np.abs(e - g1) / np.maximum(np.abs(g1), 1e-30))[LV])
    ratio = up_r[LV].sum() / up_w[LV].sum() if up_w[LV].sum() != 0 else np.nan
    out["gases"][g] = {"uptake_relerr": du, "state_relerr": de, "column_uptake_ratio": float(ratio),
                       "uptake_run": up_r.tolist(), "uptake_wrf": up_w.tolist()}
    print(f"{g:6s} {du[0]:18.2e} {du[1]:9.2e} {du[2]:6d} | {de[0]:21.2e} {de[1]:9.2e} | {ratio:.3f}")
if "Aerosol.r" in st:
    r0 = np.array(st["Aerosol.r"][0]).reshape(10, 8, nl).transpose(2, 1, 0)
    r1 = np.array(st["Aerosol.r"][-1]).reshape(10, 8, nl).transpose(2, 1, 0)
    w0 = np.array(ref["rsub_in"]["r"]); w1 = np.array(ref[a.ref]["r"])
    assert np.allclose(r0, w0, rtol=1e-12, atol=0), "run does not start at rsub_in"
    print("\nper section: relative error of the step's change in r (levels where WRF's change > 1e-6 r), max / median; end-state rel err max")
    print(f"{'comp':5s} " + " ".join(f"{'bin'+str(b+1):>22s}" for b in range(8)))
    for c, nm in enumerate(COMPS):
        dw = w1[:, :, c] - w0[:, :, c]; dr = r1[:, :, c] - r0[:, :, c]
        if not (np.abs(dw).max() > 0 or np.abs(dr).max() > 0):
            continue
        cells = []; out["comps"][nm] = {}
        for b in range(8):
            ok = (np.abs(dw[:, b]) > 1e-6 * np.maximum(np.abs(w0[:, b, c]), 1e-30)) & LV
            s = stats(np.abs(dr[ok, b] - dw[ok, b]) / np.abs(dw[ok, b]))
            se = stats((np.abs(r1[:, b, c] - w1[:, b, c]) / np.maximum(np.abs(w1[:, b, c]), 1e-30))[LV])
            out["comps"][nm][b + 1] = {"change_relerr": s, "state_relerr": se}
            cells.append(f"{s[0]:7.1e}/{s[1]:7.1e} {se[0]:6.0e}")
        print(f"{nm:5s} " + " ".join(f"{c_:>22s}" for c_ in cells))
    # mass balance: gas loss vs particle gain per level, by gas
    gain = {"H2SO4": 0, "HNO3": 1, "HCl": 2, "NH3": 4}
    print("\nexchange balance (run): max over levels of |gas loss - particle gain| / gas loss")
    for g, c in gain.items():
        key = f"CBMZColumn.{g}"
        loss = (np.array(st[key][0]) - np.array(st[key][-1])) / (1e6 * conv)
        pg = (r1[:, :, c] - r0[:, :, c]).sum(axis=1)
        ok = np.abs(loss) > 0
        print(f"  {g:6s} {np.max(np.abs(loss[ok] - pg[ok]) / np.abs(loss[ok])) if ok.any() else np.nan:.2e}")
if "Aerosol.n" in st:
    n1 = np.array(st["Aerosol.n"][-1]).reshape(8, nl).T
    wn = np.array(ref[a.ref]["n"]); wn0 = np.array(ref["rsub_in"]["n"])
    print("\nnumber: end-state rel err per bin (max):", " ".join(f"{np.max((np.abs(n1[:, b] - wn[:, b]) / np.maximum(wn[:, b], 1e-30))[LV]):.1e}" for b in range(8)))
if a.json:
    json.dump(out, open(a.json, "w"))
