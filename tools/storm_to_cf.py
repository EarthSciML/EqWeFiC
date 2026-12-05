#!/usr/bin/env python3
"""Put a WRF em_quarter_ss run and an esm run of the same case on one named, CF-labelled grid (thunderstorm sweep).

    storm_to_cf.py wrf <wrfout_d01_...> <out.nc>
    storm_to_cf.py esm <out.zarr> <case dir> <out.nc>
    storm_to_cf.py compare <esm.nc> <wrf.nc> [--every N]

`wrf` reads WRF's history file as written. `esm` reads the Zarr v3 store that EarthSciIntegrator's `output.sinks`
writes for `couplings/eqweather_wsm6_ideal_split_open.esm` (groups `3d` and `2d`, made by
data/eqwefic/thunderstorm/bin/make_case.py) and decouples the prognostic states with the case's own base state and
hybrid coefficients (couplings/lib/eqweather_dry_ideal_split_state.esm in the case):

    u = U m_uy / (c1h mu_u + c2h),  v = V m_vx / (c1h mu_v + c2h),  w = W m_y / (c1f mu_t + c2f),
    theta_m = t0 + Theta / (c1h mu_t + c2h),  q = Q / (c1h mu_t + c2h),  mu_t = mub + mu',

with mu_u, mu_v the averages of mu_t onto the faces, copied from the edge cell at the open boundaries (WRF's
calc_mu_uv). Both files get the same variables, dimensions and attributes:

    u (time, eta, y, x_stag), v (time, eta, y_stag, x), w (time, eta_stag, y, x)   [m s-1]
    theta_m, theta (time, eta, y, x)   [K]   moist and dry potential temperature
    qv, qc, qr, qi, qs, qg (time, eta, y, x)   [kg kg-1]
    ph (time, eta_stag, y, x) [m2 s-2] perturbation geopotential; z (time, eta_stag, y, x) [m] height of the w levels
    mu (time, y, x) [Pa] perturbation dry column mass; rainnc (time, y, x) [mm], WRF only

`compare` prints max|esm - wrf| / max|wrf| per variable at every (or every Nth) common output time: the measure the
3-D notes use. The esm side needs zarr >= 3 (Python >= 3.11): code/.build-cache/py313-storm/bin/python.
"""
import argparse, json, os, sys
import numpy as np
import xarray as xr

T0, G, RV_RD = 300.0, 9.81, 461.6 / 287.0
SPECIES = ('qv', 'qc', 'qr', 'qi', 'qs', 'qg')
WRF_Q = dict(qv='QVAPOR', qc='QCLOUD', qr='QRAIN', qi='QICE', qs='QSNOW', qg='QGRAUP')
LONG = dict(qv='water vapour', qc='cloud water', qr='rain', qi='cloud ice', qs='snow', qg='graupel')


def dataset(t, dx, znu, znw, f):
    """The common grid: f holds numpy arrays in (time, eta, y, x)-type order."""
    nt = len(t)
    nz, ny, nx = f['theta_m'].shape[1:]
    c = dict(time=('time', np.asarray(t, float), dict(units='seconds since 0001-01-01 00:00:00', standard_name='time',
                                                       calendar='proleptic_gregorian')),
             x=('x', (np.arange(nx) + 0.5) * dx, dict(units='m', standard_name='projection_x_coordinate', axis='X')),
             y=('y', (np.arange(ny) + 0.5) * dx, dict(units='m', standard_name='projection_y_coordinate', axis='Y')),
             x_stag=('x_stag', np.arange(nx + 1) * dx, dict(units='m', long_name='x of the u faces')),
             y_stag=('y_stag', np.arange(ny + 1) * dx, dict(units='m', long_name='y of the v faces')),
             eta=('eta', np.asarray(znu, float), dict(units='1', long_name='hybrid eta of the mass levels',
                                                      positive='down', axis='Z')),
             eta_stag=('eta_stag', np.asarray(znw, float), dict(units='1', long_name='hybrid eta of the w levels',
                                                                positive='down')))
    d3, du, dv, dw, d2 = ('time', 'eta', 'y', 'x'), ('time', 'eta', 'y', 'x_stag'), ('time', 'eta', 'y_stag', 'x'), \
        ('time', 'eta_stag', 'y', 'x'), ('time', 'y', 'x')
    meta = dict(u=(du, 'm s-1', 'eastward_wind', 'x wind'), v=(dv, 'm s-1', 'northward_wind', 'y wind'),
                w=(dw, 'm s-1', 'upward_air_velocity', 'vertical wind'),
                theta_m=(d3, 'K', None, 'moist potential temperature (1 + Rv/Rd qv) theta'),
                theta=(d3, 'K', 'air_potential_temperature', 'dry potential temperature'),
                ph=(dw, 'm2 s-2', None, 'perturbation geopotential'),
                z=(dw, 'm', 'geopotential_height', 'height of the w levels, (ph + phb)/g'),
                mu=(d2, 'Pa', None, 'perturbation dry air mass in column'),
                rainnc=(d2, 'mm', None, 'accumulated grid-scale precipitation'))
    for s in SPECIES:
        meta[s] = (d3, 'kg kg-1', None, f'{LONG[s]} mixing ratio')
    v = {}
    for k, a in f.items():
        dims, units, sn, ln = meta[k]
        at = dict(units=units, long_name=ln)
        if sn:
            at['standard_name'] = sn
        assert a.shape[0] == nt, (k, a.shape, nt)
        v[k] = (dims, np.asarray(a, float), at)
    return xr.Dataset(v, coords=c, attrs=dict(Conventions='CF-1.8'))


def from_wrf(path):
    d = xr.open_dataset(path, decode_times=False)
    g = lambda k: d[k].values
    f = dict(u=g('U'), v=g('V'), w=g('W'), theta_m=T0 + g('THM'), theta=T0 + g('T'), ph=g('PH'),
             z=(g('PH') + g('PHB')) / G, mu=g('MU'), rainnc=g('RAINNC'))
    for s in SPECIES:
        f[s] = g(WRF_Q[s])
    return dataset(d['XTIME'].values * 60.0, float(d.attrs['DX']), g('ZNU')[0], g('ZNW')[0], f)


def case_host(case):
    st = json.load(open(os.path.join(case, 'couplings', 'lib', 'eqweather_dry_ideal_split_state.esm')))
    h = st['models']['EqWeatherDryIdealSplit']['variables']
    return lambda k: np.asarray(h[k]['default'], float)


def to_tzyx(a):
    """An esm state array, (time, x, y, lev) after the record axis, as (time, lev, y, x)."""
    return np.transpose(a, (0, 3, 2, 1))


def from_esm(store, case):
    import zarr
    if int(zarr.__version__.split('.')[0]) < 3:
        sys.exit('the esm store is Zarr v3: run with code/.build-cache/py313-storm/bin/python')
    H = case_host(case)
    op = lambda g: xr.open_zarr(store, group=g, consolidated=False, decode_times=False)
    z3, z2 = op('3d'), op('2d')

    def get(ds, name):
        hits = [k for k in ds.data_vars if k == name or k.endswith('.' + name) or k.endswith('/' + name)]
        assert len(hits) == 1, (name, list(ds.data_vars))
        return ds[hits[0]]

    t = z3['time'].values.astype(float)
    mub, phb = H('mub'), H('phb')
    c1h, c2h, c1f, c2f = H('c1h'), H('c2h'), H('c1f'), H('c2f')
    msfuy, msfvx, msfty = H('msfuy'), H('msfvx'), H('msfty')
    mu = get(z2, 'mu').values  # (time, x, y)
    mut = mub[None] + mu
    pad = lambda a, ax: np.concatenate([np.take(a, [0], ax), a, np.take(a, [-1], ax)], ax)
    mx = pad(mut, 1); muu = 0.5 * (mx[:, :-1] + mx[:, 1:]); muu[:, 0], muu[:, -1] = mut[:, 0], mut[:, -1]
    my = pad(mut, 2); muv = 0.5 * (my[:, :, :-1] + my[:, :, 1:]); muv[:, :, 0], muv[:, :, -1] = mut[:, :, 0], mut[:, :, -1]
    mh = c1h[None, None, None, :] * mut[..., None] + c2h  # (time, x, y, lev)
    mf = c1f[None, None, None, :] * mut[..., None] + c2f
    f = dict(u=to_tzyx(get(z3, 'U').values * msfuy[None, :, :, None] / (c1h * muu[..., None] + c2h)),
             v=to_tzyx(get(z3, 'V').values * msfvx[None, :, :, None] / (c1h * muv[..., None] + c2h)),
             w=to_tzyx(get(z3, 'W').values * msfty[None, :, :, None] / mf),
             theta_m=to_tzyx(T0 + get(z3, 'Th').values / mh),
             ph=to_tzyx(get(z3, 'ph').values), mu=np.transpose(mu, (0, 2, 1)))
    f['z'] = (f['ph'] + to_tzyx(phb[None])) / G
    for s in SPECIES:
        f[s] = to_tzyx(get(z3, f'Q_{s}').values / mh)
    f['theta'] = f['theta_m'] / (1.0 + RV_RD * f['qv'])
    znw = H('znw')
    return dataset(t, 1.0 / float(H('rdx')), 0.5 * (znw[:-1] + znw[1:]), znw, f)


def compare(a, b, every):
    A, B = xr.open_dataset(a, decode_times=False), xr.open_dataset(b, decode_times=False)
    ts = [t for t in A['time'].values if np.any(np.abs(B['time'].values - t) < 1e-6)][::every]
    keys = [k for k in ('u', 'v', 'w', 'theta_m', 'ph', 'mu') + SPECIES if k in A and k in B]
    print('| t (min) | ' + ' | '.join(keys) + ' |')
    print('|---|' + '---|' * len(keys))
    for t in ts:
        row = []
        for k in keys:
            x, y = A[k].sel(time=t, method='nearest').values, B[k].sel(time=t, method='nearest').values
            if k == 'theta_m':
                x, y = x - T0, y - T0  # relative to the perturbation, as the notes do (Theta is theta')
            s = np.abs(y).max()
            row.append('—' if s == 0 and np.abs(x).max() == 0 else f'{np.abs(x - y).max() / (s or 1.0):.1e}')
        print(f'| {t / 60:g} | ' + ' | '.join(row) + ' |')


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest='cmd', required=True)
    w = sp.add_parser('wrf'); w.add_argument('wrfout'); w.add_argument('out')
    e = sp.add_parser('esm'); e.add_argument('store'); e.add_argument('case'); e.add_argument('out')
    c = sp.add_parser('compare'); c.add_argument('esm'); c.add_argument('wrf'); c.add_argument('--every', type=int, default=1)
    a = ap.parse_args()
    if a.cmd == 'compare':
        return compare(a.esm, a.wrf, a.every)
    ds = from_wrf(a.wrfout) if a.cmd == 'wrf' else from_esm(a.store, a.case)
    enc = {k: dict(zlib=True, complevel=4) for k in ds.data_vars}
    ds.to_netcdf(a.out, encoding=enc)
    print(f'{a.out}: {len(ds.time)} times, {", ".join(ds.data_vars)}')


if __name__ == '__main__':
    main()
