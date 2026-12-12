"""Perturbation test summary: per step K, the ammonium end error (units of G) of the step started from WRF's start
plus lam x the free run's start error, lam in {-1, -0.5, 0 (reset), +0.5, +1 (free)}; mid-level small sections and
the rest. Linear response: e(lam) = e(0) + lam g. Rectification (the even part): (e(+1) + e(-1))/2 - e(0)."""
import sys, os, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import stepdata as sd, compare as cp, msrun, metrics as mt
case, F, R, L = sys.argv[1:5]
comp = int(sys.argv[5]) if len(sys.argv) > 5 else 4
mw = msrun.case_mw(case)
def reg(x): ms = x[7:17, :4].sum(); return np.array([ms, x.sum() - ms])
out = []
print("K | start err (mid-small) | end err at lam -1, -0.5, 0, +0.5, +1 (mid-small) | odd part | even part (rectification) | rest even")
for K in sorted({int(f.split('_')[1]) for f in os.listdir(L) if f.startswith('end_')}):
    f = {0.0: f'{R}/end_{K}.npz', 1.0: f'{F}/end_{K}.npz'}
    for l in (-1.0, -0.5, 0.5):
        f[l] = f'{L}/end_{K}_{l:+.3f}.npz'
    if not all(os.path.exists(x) for x in f.values()): continue
    m = cp.air_mass(K); W = sd.wrf_state(K, 'end', mw); S = sd.wrf_state(K, 'start', mw); WP = sd.wrf_state(K-1,'end',mw)
    G = np.sum(np.abs(W['r'][:, :, comp].sum(1) - S['r'][:, :, comp].sum(1)) * m)
    e = {l: reg((np.load(p)['r'][:, :, comp] - W['r'][:, :, comp]) * m[:, None] / G) for l, p in f.items()}
    s = reg((np.load(f'{F}/end_{K-1}.npz')['r'][:, :, comp] - WP['r'][:, :, comp]) * m[:, None] / G)
    odd = (e[1.0] - e[-1.0]) / 2; even = (e[1.0] + e[-1.0]) / 2 - e[0.0]
    even5 = (e[0.5] + e[-0.5]) / 2 - e[0.0]
    out.append((K, s[0], *[e[l][0] for l in (-1, -0.5, 0, 0.5, 1)], odd[0], even[0], even5[0], even[1]))
    print(f"{K} | {s[0]:+.3f} | " + " ".join(f"{e[l][0]:+.3f}" for l in (-1.0, -0.5, 0.0, 0.5, 1.0)) +
          f" | {odd[0]:+.3f} | {even[0]:+.3f} (half-size {even5[0]:+.3f}) | {even[1]:+.4f}")
A = np.array(out)
if len(A):
    print("mean even part at lam +-1 (mid-small):", f"{A[:, 8].mean():+.3f}", "half-size:", f"{A[:, 9].mean():+.3f}",
          "| mean free end err:", f"{A[:, 6].mean():+.3f}", "| mean reset err:", f"{A[:, 4].mean():+.4f}")
