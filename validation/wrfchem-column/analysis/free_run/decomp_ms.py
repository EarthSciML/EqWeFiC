"""Per-step decomposition of the free run's ammonium error in the mid-level small sections (levels 8-17,
sections 1-4) and the rest, in units of the column ammonium step change G:
start error (free start - WRF start), reset error (reset end - WRF end), amplification = end - start - reset."""
import sys, os, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import stepdata as sd, compare as cp, msrun
case, F, R = sys.argv[1:4]
comp = int(sys.argv[4]) if len(sys.argv) > 4 else 4
mw = msrun.case_mw(case)
def ld(d, K):
    f = f'{d}/end_{K}.npz'
    return np.load(f) if os.path.exists(f) else None
def reg(x):  # x [lev, bin] -> (mid-small, rest)
    ms = x[7:17, :4].sum(); return ms, x.sum() - ms
rows = []
for K in range(365, 414):
    fe, fp, re = ld(F, K), ld(F, K-1), ld(R, K)
    if fe is None or fp is None or re is None: continue
    m = cp.air_mass(K)
    W = sd.wrf_state(K, 'end', mw); S = sd.wrf_state(K, 'start', mw); WP = sd.wrf_state(K-1, 'end', mw)
    G = np.sum(np.abs(W['r'][:, :, comp].sum(1) - S['r'][:, :, comp].sum(1)) * m)
    # free start = free end(K-1) + WRF increment, so start error = free end(K-1) - WRF end(K-1)
    es = (fp['r'][:, :, comp] - WP['r'][:, :, comp]) * m[:, None] / G
    ee = (fe['r'][:, :, comp] - W['r'][:, :, comp]) * m[:, None] / G
    er = (re['r'][:, :, comp] - W['r'][:, :, comp]) * m[:, None] / G
    rows.append((K,) + reg(es) + reg(ee) + reg(er))
A = np.array(rows)
print("K | mid-small: start, end, reset, amplification | rest: start, end, reset, amplification")
for r in A:
    K, s1, s2, e1, e2, r1, r2 = r
    print(f"{int(K)} | {s1:+.3f} {e1:+.3f} {r1:+.4f} {e1-s1-r1:+.3f} | {s2:+.3f} {e2:+.3f} {r2:+.4f} {e2-s2-r2:+.3f}")
import metrics as mt
for nm, c in (("mid-small reset", 5), ("rest reset", 6), ("mid-small end", 3), ("mid-small amplification", None)):
    x = A[:, c] if c else A[:, 3] - A[:, 1] - A[:, 5]
    print(nm, "mean", mt.fmt_ci(x, mt.BLOCK), "n", len(x))
