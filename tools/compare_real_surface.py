#!/usr/bin/env python3
"""Error tables of the surface fields of a real-data full-physics run with a land surface (stage S3,
couplings/eqweather_real_noah_conus36.run.json) against WRF history.

    compare_real_surface.py <zarr store> <wrfout file or directory> [--md out.md]

The run's zarr store holds the land state (group land: Land.tsk, albedo, emiss, cmc; soil: Land.stc, smc, sh2o), the
surface layer's lagged fields as the step left them (sfc: Lag.hfx_next, qfx_next, ust_next, znt_next, qsfc_next,
mol_next) and the held surface radiation (rad: Rad.gsw, glw, swdown). Each is compared with WRF's TSK, ALBEDO, EMISS,
CANWAT, TSLB, SMOIS, SH2O, HFX, QFX, UST, ZNT, QSFC, MOL, GSW, GLW and SWDOWN at the same model times, as
max|esm - WRF| / max|WRF| over three sets of columns: all, Noah's (land that is snow-free, not urban and unfrozen at
t = 0, the set the document runs Noah on, from WRF's first frame) and the land points Noah does not run on. TSK and
the soil temperatures are also given as max|esm - WRF| in K.
"""
import argparse, glob, os
import numpy as np
import netCDF4
import zarr

PAIRS = [('TSK', 'land', '.tsk', 1.0), ('ALBEDO', 'land', '.albedo', 1.0), ('EMISS', 'land', '.emiss', 1.0),
         ('CANWAT', 'land', '.cmc', 1000.0), ('TSLB', 'soil', '.stc', 1.0), ('SMOIS', 'soil', '.smc', 1.0),
         ('SH2O', 'soil', '.sh2o', 1.0), ('HFX', 'sfc', '.hfx_next', 1.0), ('QFX', 'sfc', '.qfx_next', 1.0),
         ('UST', 'sfc', '.ust_next', 1.0), ('ZNT', 'sfc', '.znt_next', 1.0), ('QSFC', 'sfc', '.qsfc_next', 1.0),
         ('MOL', 'sfc', '.mol_next', 1.0), ('GSW', 'rad', '.gsw', 1.0), ('GLW', 'rad', '.glw', 1.0),
         ('SWDOWN', 'rad', '.swdown', 1.0)]


def wrf_frames(path):
    files = sorted(glob.glob(os.path.join(path, 'wrfout_d01_*'))) if os.path.isdir(path) else [path]
    out = {}
    for f in files:
        nc = netCDF4.Dataset(f)
        for k, t in enumerate(b''.join(x).decode() for x in nc.variables['Times'][:]):
            d, h = t.split('_'); hh, mm, ss = (int(x) for x in h.split(':'))
            out[(int(d[-2:]) - 25) * 86400 + hh * 3600 + mm * 60 + ss] = (f, k)
        nc.close()
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('store'); ap.add_argument('wrfout'); ap.add_argument('--md')
    ap.add_argument('--times', help='comma-separated model times (s); default every time both have')
    a = ap.parse_args()
    root = zarr.open_group(a.store, mode='r')
    byt = wrf_frames(a.wrfout)
    f0, k0 = byt[0]; nc0 = netCDF4.Dataset(f0)
    g0 = lambda n: np.asarray(nc0.variables[n][k0], dtype=float)
    land = g0('XLAND') < 1.5
    noah = land & (g0('SNOW') <= 0) & (np.abs(g0('IVGTYP') - 13) > 0.5) & (g0('TSLB').min(axis=0) > 273.15)
    sets = {'all': np.ones_like(land), 'noah': noah, 'other land': land & ~noah}
    print(f'columns: all {land.size}, noah {noah.sum()}, other land {(land & ~noah).sum()}')

    def arr(group, suffix):
        grp = root[group]
        names = [k for k in grp.array_keys() if k.endswith(suffix)]
        assert len(names) == 1, (group, suffix, list(grp.array_keys()))
        return grp[names[0]]

    t_esm = np.asarray(root['land']['time'][:])
    want = None if not a.times else {float(x) for x in a.times.split(',')}
    lines = ['| t (s) | field | all max/max | noah max/max | other-land max/max | noah max abs | noah rms |', '|---|---|---|---|---|---|---|']
    for n, ts in enumerate(t_esm):
        if int(round(ts)) not in byt or (want and float(ts) not in want):
            continue
        f, k = byt[int(round(ts))]; nc = netCDF4.Dataset(f)
        for fld, grp, suf, scale in PAIRS:
            if not any(x.endswith(suf) for x in root[grp].array_keys()):
                continue
            e = np.asarray(arr(grp, suf)[n]) * scale
            e = np.moveaxis(e, list(range(e.ndim)), list(range(e.ndim))[::-1])  # (x, y[, soil]) -> ([soil,] y, x)
            w = np.asarray(nc.variables[fld][k], dtype=float)
            d = e - w
            row = []
            for s in sets.values():
                m = np.broadcast_to(s, d.shape)
                row.append(np.abs(d[m]).max() / max(np.abs(w[m]).max(), 1e-300) if m.any() else float('nan'))
            m = np.broadcast_to(noah, d.shape)
            row += [np.abs(d[m]).max(), np.sqrt(np.mean(d[m] ** 2))]
            lines.append(f'| {ts:.0f} | {fld} | ' + ' | '.join(f'{x:.2e}' for x in row) + ' |')
        nc.close()
    txt = '\n'.join(lines); print(txt)
    if a.md:
        open(a.md, 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
