#!/usr/bin/env python3
"""Error of a real-data split run against WRF binned by distance from the lateral boundary and by level.

    real_err_by_ring.py <zarr store> <wrfinput> <wrfout file or directory> [--every N] [--fields U,V,...]

Per output time and field: max|esm - WRF| in ring bins (0 = outermost row; 1-4 the relaxation rows; 5-9, 10-19,
20+ the interior), and the (k, j, i) and max of the interior (ring >= 5) maximum. Same uncoupling as
compare_real_run.py.
"""
import argparse, glob, os, sys
import numpy as np, netCDF4, zarr
sys.path.insert(0, os.path.dirname(__file__))
from compare_real_run import wrf_frames, seconds

ap = argparse.ArgumentParser(); ap.add_argument('store'); ap.add_argument('wrfinput'); ap.add_argument('wrf')
ap.add_argument('--every', type=int, default=1); ap.add_argument('--fields', default='U,V,W,THM,MU')
a = ap.parse_args()
gi = netCDF4.Dataset(a.wrfinput); g = lambda v: np.asarray(gi.variables[v][0], float)
mub, c1h, c2h, c1f, c2f = g('MUB'), g('C1H'), g('C2H'), g('C1F'), g('C2F')
msfuy, msfvx, msfty = g('MAPFAC_UY'), g('MAPFAC_VX'), g('MAPFAC_MY')
r = zarr.open_group(a.store, mode='r'); T = np.asarray(r['mass']['time'][:])
frames = {seconds(t): v for t, v in wrf_frames(a.wrf).items()}
H = lambda m: c1h[:, None, None] * m[None] + c2h[:, None, None]
bins = [(0, 0), (1, 4), (5, 9), (10, 19), (20, 10**6)]
print('t field ' + ' '.join(f'r{lo}-{min(hi,99)}' for lo, hi in bins) + '  interior-max (k,j,i)')
for n in range(1, len(T), a.every):
    t = round(float(T[n]))
    if t not in frames: continue
    get = lambda grp, nm: np.asarray(r[grp][nm][n]).T
    mu = get('mu', 'EqWeatherDryIdealSplit.mu'); mut = mub + mu
    muu = np.concatenate([mut[:, :1], .5 * (mut[:, 1:] + mut[:, :-1]), mut[:, -1:]], 1)
    muv = np.concatenate([mut[:1], .5 * (mut[1:] + mut[:-1]), mut[-1:]], 0)
    E = {'U': lambda: get('u', 'EqWeatherDryIdealSplit.U') * msfuy[None] / H(muu),
         'V': lambda: get('v', 'EqWeatherDryIdealSplit.V') * msfvx[None] / H(muv),
         'W': lambda: get('w', 'EqWeatherDryIdealSplit.W') * msfty[None] / (c1f[:, None, None] * mut[None] + c2f[:, None, None]),
         'PH': lambda: get('w', 'EqWeatherDryIdealSplit.ph'),
         'THM': lambda: get('mass', 'EqWeatherDryIdealSplit.Th') / H(mut), 'MU': lambda: mu,
         'QVAPOR': lambda: get('mass', 'EqWeatherMoistScalars.Q_qv') / H(mut)}
    f, k = frames[t]; nc = netCDF4.Dataset(f)
    for fld in a.fields.split(','):
        e = E[fld](); w = np.asarray(nc.variables[fld][k], float); d = np.abs(e - w)
        ny, nx = d.shape[-2:]; jj, ii = np.meshgrid(np.arange(ny), np.arange(nx), indexing='ij')
        ring = np.minimum.reduce([ii, jj, nx - 1 - ii, ny - 1 - jj])
        if d.ndim == 2: d = d[None]
        out = []
        for lo, hi in bins:
            m = (ring >= lo) & (ring <= hi); out.append(np.where(m[None], d, 0).max())
        di = np.where((ring >= 5)[None], d, 0); idx = np.unravel_index(np.argmax(di), di.shape)
        print(f'{t:6d} {fld:4s} ' + ' '.join(f'{x:.2e}' for x in out) + f'  {tuple(int(x) for x in idx)}', flush=True)
    nc.close()
