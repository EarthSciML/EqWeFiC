#!/usr/bin/env python3
"""Error tables of the surface fields of a real-data full-physics run with a land surface (stage S3,
couplings/eqweather_real_noah_conus36.run.json) against WRF history.

    compare_real_surface.py <zarr store> <wrfout file or directory> [--md out.md]

The run's zarr store holds the land state (group land: Land.tsk, albedo, emiss, cmc; soil: Land.stc, smc, sh2o), the
surface layer's lagged fields as the step left them (sfc: Lag.hfx_next, qfx_next, ust_next, znt_next, qsfc_next,
mol_next) and the held surface radiation (rad: Rad.gsw, glw, swdown). Each is compared with WRF's TSK, ALBEDO, EMISS,
CANWAT, TSLB, SMOIS, SH2O, HFX, QFX, UST, ZNT, QSFC, MOL, GSW, GLW and SWDOWN at the same model times, as
max|esm - WRF| / max|WRF| over the columns of each land class at t = 0 (land_classes, from WRF's first frame):
all, natural (snow-free, not urban, unfrozen: Noah's NOPAC on a natural category), snow (SNOPAC), urban (SFLX's urban
overrides) and frozen (a soil layer at or below freezing: the SNKSRC phase change), each class taking a column only if
no earlier one did (frozen, snow, urban, natural). Also the natural columns' max|esm - WRF| and rms, in the field's
units. With the snow states in the store, SNOW (Land.sneqv), SNOWH and SNOWC are compared too, and with YSU's PBLH as
the step left it (sfc: Lag.pblh_next, stage S4 couplings/eqweather_real_pbl_conus36.run.json) WRF's PBLH.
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
         ('SWDOWN', 'rad', '.swdown', 1.0), ('SNOW', 'land', '.sneqv', 1000.0), ('SNOWH', 'land', '.snowh', 1.0),
         ('SNOWC', 'land', '.snowc', 1.0), ('PBLH', 'sfc', '.pblh_next', 1.0)]
CLASSES = ['natural', 'snow', 'urban', 'frozen']


def land_classes(g0):
    """The exclusive land classes of a CONUS S3 run at t = 0, from WRF's first frame read by g0(name)."""
    land = g0('XLAND') < 1.5
    frozen = land & (g0('TSLB').min(axis=0) <= 273.15)
    snow = land & ~frozen & (g0('SNOW') > 0)
    urban = land & ~frozen & ~snow & (np.abs(g0('IVGTYP') - 13) < 0.5)
    return {'natural': land & ~frozen & ~snow & ~urban, 'snow': snow, 'urban': urban, 'frozen': frozen}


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
    cls = land_classes(g0); noah = cls['natural']
    sets = {'all': np.ones_like(noah), **cls}
    print('columns: ' + ', '.join(f'{k} {v.sum()}' for k, v in sets.items()))

    def arr(group, suffix):
        grp = root[group]
        names = [k for k in grp.array_keys() if k.endswith(suffix)]
        assert len(names) == 1, (group, suffix, list(grp.array_keys()))
        return grp[names[0]]

    t_esm = np.asarray(root['land']['time'][:])
    want = None if not a.times else {float(x) for x in a.times.split(',')}
    lines = ['| t (s) | field | ' + ' | '.join(f'{k} max/max' for k in sets) + ' | natural max abs | natural rms |',
             '|' + '---|' * (len(sets) + 4)]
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
