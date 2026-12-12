"""Compare two run_plan --json end states: per state, max |a-b| over (|a-start| change scale) and relative.
usage: endcmp.py <out_a.json> <out_b.json> [<abstol json>]"""
import json, sys, numpy as np
a, b = (json.load(open(p)) for p in sys.argv[1:3])
ABS = {"Aerosol.r": 1e-20, "Aerosol.n": 1e-2}
for k in sorted(a["states"]):
    xa0, xa = (np.array(v, dtype=float) for v in (a["states"][k][0], a["states"][k][-1]))
    xb = np.array(b["states"][k][-1], dtype=float)
    if xa.shape != xb.shape:
        print(k, "shape"); continue
    d = np.abs(xa - xb)
    if d.max() == 0:
        continue
    at = ABS.get(k, 1.0 if k.startswith("CBMZColumn.") else 1e-30)
    sc = at + 1e-4 * np.maximum(np.abs(xa), np.abs(xb))
    ch = np.abs(xa - xa0).sum()
    print(f"{k:28s} max|d|/(abstol+1e-4|x|) {np.max(d/sc):9.2e}  sum|d|/sum|change| {d.sum()/max(ch,1e-300):9.2e}  rel {np.max(d/np.maximum(np.abs(xa),1e-300)):9.2e}")
