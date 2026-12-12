#!/usr/bin/env python3
"""Error tables of a real-data split run (couplings/eqweather_real_split_conus36.run.json) against WRF history.

    compare_real_run.py <zarr store> <wrfinput> <wrfout file or directory> [--every N] [--md out.md]

The run's zarr store (one group per grid: mass, mu, u, v, w) holds the host's coupled states. They are uncoupled with
the run's own column mass exactly as the host does (u = m_uy U / (c1h mu_u + c2h), mu_u the two-point mean of
mu_t = mu_b + mu' and the edge cell's value on the boundary faces; w = m_ty W / (c1f mu_t + c2f); theta_m' and q_v
over c1h mu_t + c2h), with the geometry from wrfinput, and compared with WRF's U, V, W, PH, THM, MU and QVAPOR at the
same model times. For each time and field it prints max|esm - WRF| / max|WRF| (the C1 gate's measure,
data/eqwefic/notes/conus_scoping.md §9.6), the same over the change since t = 0, max|esm - WRF| / max|WRF - WRF(0)|,
which is the meaningful one in the first steps, and the domain RMS difference.
"""
import argparse, glob, os, sys
import numpy as np
import netCDF4
import zarr

FIELDS = ['U', 'V', 'W', 'PH', 'THM', 'MU', 'QVAPOR']


def wrf_frames(path):
    files = sorted(glob.glob(os.path.join(path, 'wrfout_d01_*'))) if os.path.isdir(path) else [path]
    out = {}
    for f in files:
        nc = netCDF4.Dataset(f)
        times = [b''.join(t).decode() for t in nc.variables['Times'][:]]
        for k, t in enumerate(times):
            out[t] = (f, k)
        nc.close()
    return out


def seconds(t):  # 'YYYY-MM-DD_HH:MM:SS' from 2012-06-25_00:00:00
    d, h = t.split('_'); day = int(d[-2:]) - 25
    hh, mm, ss = (int(x) for x in h.split(':'))
    return day * 86400 + hh * 3600 + mm * 60 + ss


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('store'); ap.add_argument('wrfinput'); ap.add_argument('wrfout')
    ap.add_argument('--every', type=int, default=1); ap.add_argument('--md')
    ap.add_argument('--classes', help='also write max|THM error| (K), lowest level and column-wise, per land class '
                    '(compare_real_surface.land_classes, from the reference\'s first frame) to this markdown file')
    a = ap.parse_args()
    gi = netCDF4.Dataset(a.wrfinput)
    g = lambda n: np.asarray(gi.variables[n][0], dtype=float)
    mub = g('MUB'); c1h, c2h, c1f, c2f = g('C1H'), g('C2H'), g('C1F'), g('C2F')
    msfuy, msfvx, msfty = g('MAPFAC_UY'), g('MAPFAC_VX'), g('MAPFAC_MY')
    root = zarr.open_group(a.store, mode='r')

    def arr(group, suffix):
        grp = root[group]
        names = [k for k in grp.array_keys() if k.endswith(suffix)]
        assert len(names) == 1, (group, suffix, list(grp.array_keys()))
        return grp[names[0]]

    t_esm = np.asarray(root['mass']['time'][:]) if 'time' in root['mass'] else None
    A = {'Th': arr('mass', '.Th'), 'Q': arr('mass', '.Q_qv'), 'mu': arr('mu', '.mu'), 'U': arr('u', '.U'),
         'V': arr('v', '.V'), 'W': arr('w', '.W'), 'ph': arr('w', '.ph')}
    # a full-physics stage also writes the WSM6 condensates (couplings/eqweather_real_wsm6_conus36.run.json)
    CONDENSATES = {'QCLOUD': '.Q_qc', 'QRAIN': '.Q_qr', 'QICE': '.Q_qi', 'QSNOW': '.Q_qs', 'QGRAUP': '.Q_qg'}
    cond = {f: arr('mass', s) for f, s in CONDENSATES.items() if any(k.endswith(s) for k in root['mass'].array_keys())}
    FIELDS = globals()['FIELDS'] + list(cond)
    frames = wrf_frames(a.wrfout)
    byt = {seconds(t): v for t, v in frames.items()}
    nc0 = netCDF4.Dataset(byt[0][0]); W0 = {f: np.asarray(nc0.variables[f][byt[0][1]], dtype=float) for f in FIELDS}
    rows = []; crows = []
    if a.classes:
        from compare_real_surface import land_classes
        cls = land_classes(lambda v: np.asarray(nc0.variables[v][byt[0][1]], dtype=float))
        cls['water'] = np.asarray(nc0.variables['XLAND'][byt[0][1]]) >= 1.5
    for n in range(0, len(t_esm), a.every):
        ts = float(t_esm[n])
        if int(round(ts)) not in byt:
            continue
        f, k = byt[int(round(ts))]; nc = netCDF4.Dataset(f)
        # zarr arrays are (time, x, y, lev); WRF's (lev, y, x): bring ours to WRF's order
        tr = lambda x: np.moveaxis(np.asarray(x), list(range(x.ndim)), list(range(x.ndim))[::-1])
        mu = tr(A['mu'][n]); mut = mub + mu
        muu = np.concatenate([mut[:, :1], 0.5 * (mut[:, 1:] + mut[:, :-1]), mut[:, -1:]], axis=1)
        muv = np.concatenate([mut[:1, :], 0.5 * (mut[1:, :] + mut[:-1, :]), mut[-1:, :]], axis=0)
        mh = c1h[:, None, None] * mut[None] + c2h[:, None, None]
        E = {'U': tr(A['U'][n]) * msfuy[None] / (c1h[:, None, None] * muu[None] + c2h[:, None, None]),
             'V': tr(A['V'][n]) * msfvx[None] / (c1h[:, None, None] * muv[None] + c2h[:, None, None]),
             'W': tr(A['W'][n]) * msfty[None] / (c1f[:, None, None] * mut[None] + c2f[:, None, None]),
             'PH': tr(A['ph'][n]), 'THM': tr(A['Th'][n]) / mh, 'MU': mu, 'QVAPOR': tr(A['Q'][n]) / mh}
        E.update({f: tr(c[n]) / mh for f, c in cond.items()})
        row = [ts]
        for fld in FIELDS:
            w = np.asarray(nc.variables[fld][k], dtype=float); d = E[fld] - w
            row += [np.abs(d).max() / max(np.abs(w).max(), 1e-300), np.abs(d).max() / max(np.abs(w - W0[fld]).max(), 1e-300),
                    np.sqrt(np.mean(d * d))]
        rows.append(row)
        if a.classes:
            d = np.abs(E['THM'] - np.asarray(nc.variables['THM'][k], dtype=float))
            crows.append([ts] + [x for c in cls.values() for x in (d[0][c].max(), d[:, c].max())])
        nc.close()
    hdr = '| t (s) | step | ' + ' | '.join(f'{f} max/max | {f} max/maxΔ | {f} rms' for f in FIELDS) + ' |'
    lines = [hdr, '|' + '---|' * (2 + 3 * len(FIELDS))]
    for r in rows:
        lines.append(f'| {r[0]:.0f} | {r[0] / 180:.0f} | ' + ' | '.join(f'{x:.2e}' for x in r[1:]) + ' |')
    txt = '\n'.join(lines)
    print(txt)
    if a.md:
        open(a.md, 'w').write(txt + '\n')
    if a.classes:
        cl = ['| t (s) | ' + ' | '.join(f'{c} ({m.sum()}) k=1 | {c} any k' for c, m in cls.items()) + ' |',
              '|' + '---|' * (1 + 2 * len(cls))]
        cl += [f'| {r[0]:.0f} | ' + ' | '.join(f'{x:.3f}' for x in r[1:]) + ' |' for r in crows]
        print('\nmax |THM error| (K) per land class\n' + '\n'.join(cl))
        open(a.classes, 'w').write('\n'.join(cl) + '\n')


if __name__ == '__main__':
    main()
