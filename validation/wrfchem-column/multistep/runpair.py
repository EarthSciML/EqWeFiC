#!/usr/bin/env python3
"""Two runs' end states per gas against each other, in units of WRF-Chem's own column step change G
(sum |a - b| m / G), with each run's error against WRF-Chem; for tolerance-convergence checks of the gas chemistry.

  runpair.py <case> <outdir A> <outdir B> K0-K1 [number of gases]
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gasscore import NAMES, case_mw, cp, load, sd  # noqa: E402

case, A, B, rg = sys.argv[1:5]
top = int(sys.argv[5]) if len(sys.argv) > 5 else 12
k0, k1 = map(int, rg.split("-"))
mw = case_mw(case)
res = {}
for K in range(k0, k1 + 1):
    a, b = load(A, K), load(B, K)
    if a is None or b is None:
        continue
    we, ws = sd.wrf_state(K, "end", mw)["gas"], sd.wrf_state(K, "start", mw)["gas"]
    m = cp.air_mass(K)
    for g in we:
        r, s = np.asarray(we[g], float), np.asarray(ws[g], float)
        G = np.sum(np.abs(r - s) * m)
        x, y = np.asarray(a[g], float), np.asarray(b[g], float)
        res.setdefault(g, []).append((np.sum(np.abs(x - y) * m) / G, np.sum(np.abs(x - r) * m) / G,
                                      np.sum(np.abs(y - r) * m) / G, K))
print(f"steps {sorted({v[3] for lst in res.values() for v in lst})}")
print("gas | name | |A-B|/G mean | max | A vs WRF-Chem | B vs WRF-Chem")
for g, lst in sorted(res.items(), key=lambda kv: -np.mean([v[0] for v in kv[1]]))[:top]:
    v = np.array([x[:3] for x in lst])
    print(f"{g} | {NAMES.get(g, '')} | {v[:, 0].mean():.2e} | {v[:, 0].max():.2e} | {v[:, 1].mean():.2e} | "
          f"{v[:, 2].mean():.2e}")
