#!/usr/bin/env python3
"""Per-step signed column error (units of WRF's step change G) and relative column error for chosen gases.
gasts.py <case> <outdir> GAS[,GAS...] [K0-K1]"""
import sys
import numpy as np
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from gasscore import load, cp, sd, case_mw
case, od, gs = sys.argv[1:4]
k0, k1 = map(int, (sys.argv[4] if len(sys.argv) > 4 else "364-413").split("-"))
gs = gs.split(","); mw = case_mw(case)
print("K | " + " | ".join(f"{g} signed/G  colrel" for g in gs))
for K in range(k0, k1 + 1):
    o = load(od, K)
    if o is None: continue
    we, ws = sd.wrf_state(K, "end", mw)["gas"], sd.wrf_state(K, "start", mw)["gas"]
    m = cp.air_mass(K); row = []
    for g in gs:
        a, r, s = (np.asarray(x[g], float) for x in (o, we, ws))
        G = np.sum(np.abs(r - s) * m)
        row.append(f"{np.sum((a-r)*m)/G:+.3e} {np.sum((a-r)*m)/np.sum(r*m):+.2e}")
    print(K, "|", " | ".join(row))
