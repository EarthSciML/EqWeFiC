#!/usr/bin/env python3
"""Fill the inline tests of components/atmospheric_dynamics/wrf_arw_3d/lateral_boundary_frame.esm and
lateral_relaxation.esm from r8 WRF dumps of the coarse-CONUS dynamics-only reference run.

usage: fill_wrf_lbc_tests.py [<dump-dir>]

<dump-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/conus36/lbc/run/dumps: the 'lbc',
'lbc_rk', 'lbc_q' and 'lbc_w' dumps of the ctessum-claude/WRF fork (branch earthsciml-instrumented, inserted by
data/eqwefic/conus36/lbc/instrument_lbc.py; notes in data/eqwefic/notes/conus_lbc.md) on the first 64 steps of
consist_r8_1core_dynonly_diff1 (36 km, 125 x 85 x 40, dt 180 s, spec_bdy_width 5, spec_zone 1, relax_zone 4,
spec_exp 0). This only extracts numbers; the components' equations are hand-written. Tests are replaced by id.

The 125 x 85 domain is FOLDED to 14 x 14 for the tests: the mass columns 1..7 and 119..125 and rows 1..7 and 79..85
are kept (u faces 1..8 and 120..126, v faces likewise; face 8 is never read), with the bottom NLEV levels. Distance
from the nearest edge is preserved up to 7, and the relaxation reads distance <= 5 only, so every kept point sees
the same weights it has in WRF -- but NOT the same along-edge neighbours: a relaxed point next to the seam (e.g. row 7
of the west strip) has row 79 as its folded neighbour instead of row 8, so its five-point Laplacian has no WRF
counterpart. At those points (and only those) the expected relaxation is relax_bdytend's formula evaluated in numpy on
the folded inputs, F1 fls0 - F2 (fls1 + fls2 + fls3 + fls4 - 4 fls0) with lbc_fcx_gcx's F1 and F2 read from the dump;
the script first checks that the same numpy evaluation reproduces WRF's value at every other point to 1e-12. The
boundary strips are restricted to the kept along-edge points.
"""
import json
import os
import sys

import numpy as np

DUMPS = sys.argv[1] if len(sys.argv) > 1 else \
    '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/conus36/lbc/run/dumps'
HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.join(HERE, '..', 'components', 'atmospheric_dynamics', 'wrf_arw_3d')
REL = 1e-9
NXF, NYF, NL = 14, 14, 8        # the folded test domain
NX, NY, BW = 125, 85, 5          # the WRF domain
BUILD = ('WRF 4.8 r8 build (gfortran -fdefault-real-8, code/.build-cache/wrf-r8-real-consist-lbc: the consistent '
         'double-precision real-data build plus the lbc dumps of instrument_lbc.py), coarse-CONUS dynamics-only run '
         'consist_r8_1core_dynonly_diff1 (2012-06-25 00Z, 36 km, 125 x 85 x 40, dt 180 s, spec_bdy_width 5, spec_zone 1, '
         'relax_zone 4, spec_exp 0), folded to 14 x 14 x 8 (see tools/fill_wrf_lbc_tests.py)')
XM = list(range(7)) + list(range(NX - 7, NX))
YM = list(range(7)) + list(range(NY - 7, NY))
XU = list(range(8)) + list(range(NX + 1 - 7, NX + 1))
YV = list(range(8)) + list(range(NY + 1 - 7, NY + 1))
KM, KN = list(range(NL)), list(range(NL + 1))
SH = {'U': ('x_stag', 'y', 'lev'), 'V': ('x', 'y_stag', 'lev'), 'PH': ('x', 'y', 'lev_nodes'), 'T': ('x', 'y', 'lev'),
      'QV': ('x', 'y', 'lev'), 'MU': ('x', 'y')}
FOLD = {'U': (XU, YM, KM), 'V': (XM, YV, KM), 'PH': (XM, YM, KN), 'T': (XM, YM, KM), 'QV': (XM, YM, KM), 'MU': (XM, YM, None)}
EXT = {'U': (NX + 1, NY), 'V': (NX, NY + 1), 'PH': (NX, NY), 'T': (NX, NY), 'QV': (NX, NY), 'MU': (NX, NY)}
PREF = {'U': 'u', 'V': 'v', 'PH': 'ph', 'T': 't', 'QV': 'qv', 'MU': 'mu'}


def load(name, call):
    v = json.load(open(f'{DUMPS}/esm_dump_{name}_{call}.json'))['vars']
    return {k: (np.array(x['data'], dtype=float).reshape(x['shape'], order='F') if x['shape']
                else float(np.array(x['data'], dtype=float).ravel()[0])) for k, x in v.items()}


def ijk(a):
    """Fortran (i, k, j) -> (i, j, k); 2-D passes through"""
    return np.transpose(a, (0, 2, 1)) if a.ndim == 3 else a


def fold(f, a):
    xi, yj, kk = FOLD[f]
    a = a[np.ix_(xi, yj)] if a.ndim == 2 else a[np.ix_(xi, yj, kk)]
    return a


def dist(ex, ey):
    i = np.arange(ex)[:, None]
    j = np.arange(ey)[None, :]
    return 1 + np.minimum(np.minimum(i, ex - 1 - i), np.minimum(j, ey - 1 - j))


def frame(d, f, bt):
    """B0 (bt = '') or Bt (bt = 't') of field f on the full WRF domain [i, j, k], 0 beyond the strips"""
    ex, ey = EXT[f]
    p = PREF[f] + '_b' + bt
    xs, xe, ys, ye = (d[p + s] for s in ('xs', 'xe', 'ys', 'ye'))  # [along, k, b]
    nk = xs.shape[1]
    F = np.zeros((ex, ey, nk))
    for b in range(BW):
        F[b, :, :] = xs[:, :, b]
        F[ex - 1 - b, :, :] = xe[:, :, b]
    for b in range(BW):
        F[:, b, :] = ys[:, :, b]
        F[:, ey - 1 - b, :] = ye[:, :, b]
    return F[:, :, 0] if f == 'MU' else F


def strips(d, f):
    """the folded strips as the frame component's parameters: [bdy, k, along] (MU [bdy, along])"""
    xi, yj, kk = FOLD[f]
    ov = {}
    for bt in ('', 't'):
        for s, along in (('xs', yj), ('xe', yj), ('ys', xi), ('ye', xi)):
            a = d[PREF[f] + '_b' + bt + s]
            a = a[:, 0, :].T[:, along] if f == 'MU' else np.transpose(a, (2, 1, 0))[:, kk][:, :, along]
            ov[f'{f}_b{bt}{s}'] = a.tolist()
    return ov


def check(model, var, f, ref):
    sh = SH[f]
    idx = ['i', 'j', 'k'][:len(sh)]
    tol = REL * float(np.abs(ref).max())
    return {'variable': f'{model}.{var}', 'time': 0.0, 'reduce': 'Linf_error', 'expected': 0.0,
            'tolerance': {'abs': tol, 'rel': 0.0},
            'reference': {'op': 'faq', 'output_idx': idx, 'args': [], 'ranges': {n: {'from': x} for n, x in zip(idx, sh)},
                          'expr': {'op': 'index', 'args': [{'op': 'const', 'args': [], 'value': ref.tolist()}, *idx]}}}


def rules():
    r = '${ESD_ROOT}/grids/wrf_arw_c/rules/'
    names = ['wrf_diff_x_open', 'wrf_diff_y_open', 'wrf_div_x', 'wrf_div_y', 'wrf_diff_x_v_open', 'wrf_div_x_v',
             'wrf_diff_y_u_open', 'wrf_div_y_u', 'wrf_diff_x_w_open', 'wrf_div_x_w', 'wrf_diff_y_w_open', 'wrf_div_y_w',
             'wrf_diff_x_2d_open', 'wrf_div_x_2d', 'wrf_diff_y_2d_open', 'wrf_div_y_2d']
    return [{'ref': f'{r}{n}.esm', 'bindings': {'NX': NXF, 'NY': NYF, 'NLEV': NL}} for n in names]


def boundary_values(d, q):
    """B = B0 + dtbc Bt of every field on the full domain"""
    B = {}
    for f in SH:
        src = q if f == 'QV' else d
        B[f] = frame(src, f, '') + src['dtbc'] * frame(src, f, 't')
    return B


def ring1(f):
    ex, ey = EXT[f]
    return dist(ex, ey) == 1


def frame_test(step, rkcall):
    m = 'WRFLateralBoundaryFrame'
    d, q = load('lbc', step), load('lbc_q', step)
    ov = {}
    for f in SH:
        ov.update({f'{m}.{k}': v for k, v in strips(q if f == 'QV' else d, f).items()})
    ov.update({f'{m}.dtbc': d['dtbc'], f'{m}.ph': fold('PH', ijk(d['ph_2'])).tolist(), f'{m}.mut': fold('MU', d['mut']).tolist(),
               f'{m}.c1f': d['c1f'][KN].tolist(), f'{m}.c2f': d['c2f'][KN].tolist()})
    B = boundary_values(d, q)
    asserts = [check(m, f'B_{f}', f, fold(f, B[f])) for f in SH]
    what = ('B_* against B0 + dtbc Bt assembled from the same wrfbdy strips in numpy the way relax_bdytend and '
            'spec_bdyupdate index them (field_bdy_xs(j, k, b) at distance b from the west edge, and so on)')
    if rkcall is not None:
        r = load('lbc_rk', rkcall)
        assert r['rk_step'] == 1.0 and r['dtbc'] == d['dtbc']
        for var, f, key in (('dU_spec', 'U', 'ru_tend_spec'), ('dV_spec', 'V', 'rv_tend_spec'), ('dTh_spec', 'T', 't_tend_spec'),
                            ('dPHc_spec', 'PH', 'ph_tend_spec'), ('dmu_spec', 'MU', 'mu_tend_spec')):
            a = ijk(r[key])
            ref = np.where(ring1(f)[:, :, None] if a.ndim == 3 else ring1(f), a, 0.0)
            asserts.append(check(m, var, f, fold(f, ref)))
        a = ijk(q['qv_tend_post'])
        asserts.append(check(m, 'dQV_spec', 'QV', fold('QV', np.where(ring1('QV')[:, :, None], a, 0.0))))
        what += ('; and the specified-ring tendencies against the ring of ru/rv/t/ph/mu_tend after spec_bdy_dry (lbc_rk '
                 f'call {rkcall}, RK stage 1) and of moist_tend(P_QV) after spec_bdy_scalar, zero elsewhere')
    return {'id': f'conus36_step{step}', 'description': f'Big step {step} of the coarse-CONUS run (dtbc {d["dtbc"]:.0f} s): '
            f'{what}. {BUILD}. Tolerance 1e-9 of each field\'s max |value|, rel 0.',
            'time_span': {'start': 0.0, 'end': 0.0}, 'parameter_overrides': ov, 'assertions': asserts}


def seam(f):
    """folded points whose five-point stencil crosses the fold (a neighbour that is not the WRF neighbour)"""
    xi, yj, _ = FOLD[f]
    xi, yj = np.array(xi), np.array(yj)
    bad = np.zeros((len(xi), len(yj)), bool)
    bx = np.zeros(len(xi), bool)
    bx[:-1] |= np.diff(xi) != 1
    bx[1:] |= np.diff(xi) != 1
    by = np.zeros(len(yj), bool)
    by[:-1] |= np.diff(yj) != 1
    by[1:] |= np.diff(yj) != 1
    bad[bx, :] = True
    bad[:, by] = True
    return bad


def relax_numpy(d, f, dB):
    """relax_bdytend on a folded field dB [i, j, (k)] with the dump's fcx, gcx (index = distance - 1)"""
    a = dB if dB.ndim == 3 else dB[:, :, None]
    ex, ey = a.shape[:2]
    dd = dist(ex, ey)
    L = np.zeros_like(a)
    L[1:-1, 1:-1] = a[:-2, 1:-1] + a[2:, 1:-1] + a[1:-1, :-2] + a[1:-1, 2:] - 4 * a[1:-1, 1:-1]
    fcx = np.where(dd <= BW, d['fcx'][np.minimum(dd, BW) - 1], 0.0)[:, :, None]
    gcx = np.where(dd <= BW, d['gcx'][np.minimum(dd, BW) - 1], 0.0)[:, :, None]
    R = fcx * a - gcx * L
    return R if dB.ndim == 3 else R[:, :, 0]


def expected(d, f, dB, wrf):
    """WRF's value, except on the seam points (see the module docstring)"""
    R = relax_numpy(d, f, dB)
    s = seam(f)
    m = s[:, :, None] if wrf.ndim == 3 else s
    scale = float(np.abs(wrf).max())
    err = float(np.abs(np.where(m, 0.0, R - wrf)).max())
    assert err <= 1e-12 * scale, (f, err, scale)
    return np.where(m, R, wrf), int(np.count_nonzero(np.where(m, R, 0.0) != 0.0))


def relax_test(step):
    m = 'WRFLateralRelaxation'
    d, q = load('lbc', step), load('lbc_q', step)
    assert q['dtbc'] == d['dtbc'] and d['dt'] == 180.0
    for k in ('u_save_pre', 'v_save_pre', 'ph_save_pre', 't_save_pre', 'mu_tend_pre'):
        assert np.abs(d[k]).max() == 0.0
    B = boundary_values(d, q)
    ov = {f'{m}.B_{f}': fold(f, B[f]).tolist() for f in SH}
    ov.update({f'{m}.ru': fold('U', ijk(d['ru'])).tolist(), f'{m}.rv': fold('V', ijk(d['rv'])).tolist(),
               f'{m}.ph': fold('PH', ijk(d['ph_2'])).tolist(), f'{m}.theta_p': fold('T', ijk(d['t_2'])).tolist(),
               f'{m}.qv': fold('QV', ijk(q['qv'])).tolist(), f'{m}.mu': fold('MU', d['mu_2']).tolist(),
               f'{m}.mut': fold('MU', d['mut']).tolist(),
               f'{m}.c1h': d['c1h'][KM].tolist(), f'{m}.c2h': d['c2h'][KM].tolist(),
               f'{m}.c1f': d['c1f'][KN].tolist(), f'{m}.c2f': d['c2f'][KN].tolist(), f'{m}.dt': d['dt']})
    qrel = ijk(q['qv_tend_post'] - q['qv_tend_pre'])
    qrel = np.where(ring1('QV')[:, :, None], 0.0, qrel)
    mt = fold('MU', d['mut'])
    mass = lambda c1, c2, kk: d[c1][kk][None, None, :] * mt[:, :, None] + d[c2][kk][None, None, :]  # noqa: E731
    phi = {'U': fold('U', ijk(d['ru'])), 'V': fold('V', ijk(d['rv'])), 'PH': fold('PH', ijk(d['ph_2'])) * mass('c1f', 'c2f', KN),
           'T': fold('T', ijk(d['t_2'])) * mass('c1h', 'c2h', KM), 'QV': fold('QV', ijk(q['qv'])) * mass('c1h', 'c2h', KM),
           'MU': fold('MU', d['mu_2'])}
    wrf = {'U': fold('U', ijk(d['u_relax'])), 'V': fold('V', ijk(d['v_relax'])), 'PH': fold('PH', ijk(d['ph_relax'])),
           'T': fold('T', ijk(d['t_relax'])), 'MU': fold('MU', d['mu_tend_relax']), 'QV': fold('QV', qrel)}
    asserts, nseam = [], 0
    for f in SH:
        e, n = expected(d, f, fold(f, B[f]) - phi[f], wrf[f])
        nseam += n
        asserts.append(check(m, f'relax_{f}', f, e))
    return {'id': f'conus36_step{step}', 'description': f'Big step {step} of the coarse-CONUS run (RK stage 1, dtbc '
            f'{d["dtbc"]:.0f} s): relax_bdy_dry\'s u_save, v_save, ph_save, t_save and its increment of mu_tend, and '
            'relax_bdy_scalar\'s increment of moist_tend(P_QV) off the specified ring, from the step-start fields and the '
            'boundary values B = B0 + dtbc Bt of the wrfbdy strips (assembled in numpy as the frame test checks); at '
            'the points next to the fold of the folded domain, whose WRF neighbours are not in the test, the expected '
            'value is relax_bdytend\'s formula on the folded inputs instead (tools/fill_wrf_lbc_tests.py). '
            f'{BUILD}. Tolerance 1e-9 of each field\'s max |value|, rel 0.',
            'time_span': {'start': 0.0, 'end': 0.0}, 'operator_imports': rules(), 'parameter_overrides': ov,
            'assertions': asserts}


def put(fname, model, tests):
    p = os.path.join(COMP, fname)
    doc = json.load(open(p))
    for k, v in (('NX', NXF), ('NY', NYF), ('NLEV', NL)):
        doc['metaparameters'][k]['default'] = v
    old = {t['id']: t for t in doc['models'][model].get('tests', [])}
    for t in tests:
        old[t['id']] = t
    doc['models'][model]['tests'] = list(old.values())
    json.dump(doc, open(p, 'w'), indent=1)
    print(fname, len(tests), 'tests', sum(len(t['assertions']) for t in tests), 'assertions')


if __name__ == '__main__':
    put('lateral_boundary_frame.esm', 'WRFLateralBoundaryFrame',
        [frame_test(1, 1), frame_test(40, 118), frame_test(61, None)])
    put('lateral_relaxation.esm', 'WRFLateralRelaxation', [relax_test(2), relax_test(40), relax_test(61)])
