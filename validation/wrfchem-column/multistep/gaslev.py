#!/usr/bin/env python3
"""Per-level signed error of one gas: (ours - WRF)/|column G| * level mass share, and relative per level, at chosen steps.
gaslev.py <case> <outdir> GAS K[,K...]"""
import sys
import numpy as np
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from gasscore import load, cp, sd, case_mw
case, od, g, ks = sys.argv[1:5]
mw = case_mw(case)
for K in map(int, ks.split(",")):
    o = load(od, K); we, ws = sd.wrf_state(K, "end", mw)["gas"], sd.wrf_state(K, "start", mw)["gas"]
    m = cp.air_mass(K); a, r, s = (np.asarray(x[g], float) for x in (o, we, ws))
    G = np.sum(np.abs(r - s) * m)
    c = (a - r) * m / G
    print(f"K={K} total {c.sum():+.3e}; per-level contribution (levels 1..59):")
    print(np.array2string(c, precision=1, max_line_width=150))
    print(" rel:", np.array2string((a - r) / r, precision=1, max_line_width=150))
