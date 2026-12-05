#!/usr/bin/env python3
"""Where the error of a real-data split run sits: per field, max |esm - WRF| over the ring k = 1..5 and over the
interior beyond it, and the (i, j, k) of the maximum, at one output time.

    locate_real_err.py <zarr store> <wrfinput> <wrfout file> <step index>
"""
import sys, numpy as np, netCDF4, zarr
sys.path.insert(0, __import__('os').path.dirname(__file__))
store, wi, wo, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
gi = netCDF4.Dataset(wi); g = lambda v: np.asarray(gi.variables[v][0], float)
mub, c1h, c2h, c1f, c2f = g('MUB'), g('C1H'), g('C2H'), g('C1F'), g('C2F')
msfuy, msfvx, msfty = g('MAPFAC_UY'), g('MAPFAC_VX'), g('MAPFAC_MY')
r = zarr.open_group(store, mode='r'); t = float(r['mass']['time'][n])
get = lambda grp, nm: np.asarray(r[grp][nm][n]).T   # (x, y, lev) -> (lev, y, x)
mu = get('mu', 'EqWeatherDryIdealSplit.mu'); mut = mub + mu
muu = np.concatenate([mut[:, :1], .5 * (mut[:, 1:] + mut[:, :-1]), mut[:, -1:]], 1)
muv = np.concatenate([mut[:1], .5 * (mut[1:] + mut[:-1]), mut[-1:]], 0)
H = lambda m: c1h[:, None, None] * m[None] + c2h[:, None, None]
E = {'U': get('u', 'EqWeatherDryIdealSplit.U') * msfuy[None] / H(muu),
     'V': get('v', 'EqWeatherDryIdealSplit.V') * msfvx[None] / H(muv),
     'W': get('w', 'EqWeatherDryIdealSplit.W') * msfty[None] / (c1f[:, None, None] * mut[None] + c2f[:, None, None]),
     'PH': get('w', 'EqWeatherDryIdealSplit.ph'), 'THM': get('mass', 'EqWeatherDryIdealSplit.Th') / H(mut),
     'MU': mu, 'QVAPOR': get('mass', 'EqWeatherMoistScalars.Q_qv') / H(mut)}
nc = netCDF4.Dataset(wo); times = [b''.join(x).decode() for x in nc.variables['Times'][:]]
k = [i for i, s in enumerate(times) if (int(s[8:10]) - 25) * 86400 + int(s[11:13]) * 3600 + int(s[14:16]) * 60 + int(s[17:19]) == round(t)][0]
print(f't = {t:.0f} s (wrfout record {k})')
for f, e in E.items():
    w = np.asarray(nc.variables[f][k], float); d = np.abs(e - w); ny, nx = d.shape[-2:]
    jj, ii = np.meshgrid(np.arange(ny), np.arange(nx), indexing='ij')
    ring = np.minimum.reduce([ii, jj, nx - 1 - ii, ny - 1 - jj])   # 0 = outermost
    for lo, hi, lab in [(0, 0, 'ring1'), (1, 4, 'ring2-5'), (5, 10**6, 'interior')]:
        m = (ring >= lo) & (ring <= hi); dm = np.where(m, d, 0) if d.ndim == 2 else np.where(m[None], d, 0)
        idx = np.unravel_index(np.argmax(dm), dm.shape)
        print(f'  {f:7s} {lab:9s} max|d| {dm.max():.3e}  at {tuple(int(x) for x in idx)}  (max|WRF| {np.abs(w).max():.3e})')
