#!/usr/bin/env python3
"""Fill the inline tests of components/atmospheric_dynamics/wrf_arw_3d/smag2d_km.esm and
scalar_horizontal_diffusion.esm from r8 WRF dumps of the coarse-CONUS dynamics-only reference run.

usage: fill_wrf_smag_tests.py [<dump-dir>]

<dump-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/conus36/smag/run/dumps: the 'smag_km',
'smag_bc' and 'diff1q' dumps of the ctessum-claude/WRF fork (branch earthsciml-instrumented, inserted by
data/eqwefic/conus36/smag/instrument_smag.py; notes in data/eqwefic/notes/conus_c1.md) on big steps 1, 2 and 40 of
consist_r8_1core_dynonly_diff1 (36 km, 125 x 85 x 40, dt 180 s, diff_opt 1, km_opt 4, c_s 0.25, specified
boundaries). This only extracts numbers; the components' equations are hand-written. Tests are replaced by id.

The 125 x 85 domain is FOLDED to 10 x 10 for the tests: the mass columns 1..5 and 121..125 and rows 1..5 and 81..85
are kept (the corners, u and v faces 1..5 and 121..126 / 81..86), with the levels 1, 20 and 40. Every kept point is
at the same distance from the edge it has in WRF up to 5, so the edge ring the closure and the diffusion leave out
is tested where WRF has it. A point whose stencil crosses the fold (the fifth column and row for the corner mean of
D12, the fifth and sixth for the diffusion) reads a neighbour that is not its WRF neighbour; there, and only there,
the expected value is the WRF formula evaluated in numpy on the folded inputs. The script first checks that the same
numpy evaluation reproduces WRF's value at every point of the full domain to 1e-13.
"""
import json
import os
import sys

import numpy as np

DUMPS = sys.argv[1] if len(sys.argv) > 1 else \
    '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/conus36/smag/run/dumps'
HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.join(HERE, '..', 'components', 'atmospheric_dynamics', 'wrf_arw_3d')
REL = 1e-9
NF, NL = 10, 3
STEPS = (1, 2, 40)
KM = [0, 19, 39]                       # levels 1, 20, 40
XM = list(range(5)) + list(range(120, 125))
YM = list(range(5)) + list(range(80, 85))
XS = list(range(5)) + list(range(120, 126))
YS = list(range(5)) + list(range(80, 86))
BUILD = ('WRF 4.8 r8 build (gfortran -fdefault-real-8, code/.build-cache/wrf-r8-real-consist-lbc: the consistent '
         'double-precision real-data build plus the lbc dumps and the smag/diff1 dumps of instrument_smag.py), '
         'coarse-CONUS dynamics-only run consist_r8_1core_dynonly_diff1 (2012-06-25 00Z, 36 km, 125 x 85 x 40, '
         'dt 180 s, diff_opt 1, km_opt 4, c_s 0.25, khdif 0, kvdif 0, specified boundaries spec_zone 1), folded to '
         '10 x 10 with levels 1, 20, 40 (see tools/fill_wrf_smag_tests.py)')
ESD = '${ESD_ROOT}/grids/wrf_arw_c/'


def load(name, call):
    v = json.load(open(f'{DUMPS}/esm_dump_{name}_{call}.json'))['vars']
    return {k: (np.array(x['data'], dtype=float).reshape(x['shape'], order='F') if x['shape']
                else float(np.array(x['data'], dtype=float).ravel()[0])) for k, x in v.items()}


def ijk(a):
    """Fortran (i, k, j) -> (i, j, k); 2-D passes through"""
    return np.transpose(a, (0, 2, 1)) if a.ndim == 3 else a


def fold(a, xi, yj, levels=True):
    return a[np.ix_(xi, yj, KM)] if a.ndim == 3 and levels else a[np.ix_(xi, yj)]


def seam_mask(n, cols):
    """1-D mask of the folded indices listed (0-based) on a length-n axis"""
    m = np.zeros(n, bool)
    m[list(cols)] = True
    return m


def ring(a):
    a = a.copy()
    a[0] = a[-1] = 0.0
    a[:, 0] = a[:, -1] = 0.0
    return a


def smag_numpy(D11, D22, D12, msftx, msfty, dx, dy, c_s):
    d12c = 0.25 * (D12[:-1, :-1] + D12[:-1, 1:] + D12[1:, :-1] + D12[1:, 1:])
    def2 = 0.25 * (D11 - D22) ** 2 + d12c ** 2
    ml = np.sqrt(dx / msftx * dy / msfty)[:, :, None]
    return ring(np.minimum(c_s * c_s * ml * ml * np.sqrt(def2), 10.0 * ml))


def hdiff_numpy(f, K, mut, c1h, c2h, mx, my, mux, muy, mvx, mvy, rdx, rdy):
    M = c1h[None, None, :] * mut[:, :, None] + c2h[None, None, :]
    Fx = (mux[1:-1] / muy[1:-1])[:, :, None] * 0.5 * (M[1:] + M[:-1]) * 0.5 * (K[1:] + K[:-1]) * (f[1:] - f[:-1]) * rdx
    Fy = (mvy[:, 1:-1] / mvx[:, 1:-1])[:, :, None] * 0.5 * (M[:, 1:] + M[:, :-1]) * 0.5 * (K[:, 1:] + K[:, :-1]) * \
        (f[:, 1:] - f[:, :-1]) * rdy
    t = np.zeros_like(f)
    t[1:-1] += (Fx[1:] - Fx[:-1]) * rdx
    t[:, 1:-1] += (Fy[:, 1:] - Fy[:, :-1]) * rdy
    return ring(t * (mx * my)[:, :, None])


def expected(full_numpy, wrf, folded_numpy, seam):
    scale = float(np.abs(wrf).max())
    err = float(np.abs(full_numpy - wrf).max())
    assert err <= 1e-13 * scale, (err, scale)
    w = fold(wrf, XM, YM)
    s = seam[:, :, None]
    return np.where(s, folded_numpy, w), scale


def check(model, var, ref, scale, shape=('x', 'y', 'lev')):
    idx = ['i', 'j', 'k'][:len(shape)]
    return {'variable': f'{model}.{var}', 'time': 0.0, 'reduce': 'Linf_error', 'expected': 0.0,
            'tolerance': {'abs': REL * scale, 'rel': 0.0},
            'reference': {'op': 'faq', 'output_idx': idx, 'args': [], 'ranges': {n: {'from': x} for n, x in zip(idx, shape)},
                          'expr': {'op': 'index', 'args': [{'op': 'const', 'args': [], 'value': ref.tolist()}, *idx]}}}


def imports(names):
    return [{'ref': f'{ESD}{n}.esm', 'bindings': {'NX': NF, 'NY': NF, 'NLEV': NL}} for n in names]


def smag_test(step):
    m = 'WRFSmagorinsky2DKm'
    a, b = load('smag_km', step), load('smag_bc', step)
    D11, D22, D12 = ijk(a['defor11']), ijk(a['defor22']), ijk(a['defor12'])
    full = smag_numpy(D11, D22, D12, a['msftx'], a['msfty'], a['dx'], a['dy'], a['c_s'])
    f11, f22 = fold(D11, XM, YM), fold(D22, XM, YM)
    f12 = fold(D12, XS, YS)
    fmx, fmy = fold(a['msftx'], XM, YM), fold(a['msfty'], XM, YM)
    folded = smag_numpy(f11, f22, f12, fmx, fmy, a['dx'], a['dy'], a['c_s'])
    seam = seam_mask(NF, [4])[:, None] | seam_mask(NF, [4])[None, :]
    for k in ('xkmh', 'xkhh', 'xkmv'):     # phy_bc changes nothing (specified boundaries)
        assert np.array_equal(a[k], b[k]), k
    km, skm = expected(full, ijk(b['xkmh']), folded, seam)
    kh, skh = expected(full * 3.0, ijk(b['xkhh']), folded * 3.0, seam)
    assert np.array_equal(b['xkmv'], b['xkmh'])
    ov = {f'{m}.D11': f11.tolist(), f'{m}.D22': f22.tolist(), f'{m}.D12': f12.tolist(), f'{m}.msftx': fmx.tolist(),
          f'{m}.msfty': fmy.tolist(), f'{m}.dx': a['dx'], f'{m}.dy': a['dy'], f'{m}.c_s': a['c_s']}
    asserts = [check(m, 'xkmh', km, skm), check(m, 'xkhh', kh, skh), check(m, 'xkmv', km, skm),
               check(m, 'xkhv', np.zeros_like(km), 1.0)]
    capped = int(np.sum(full >= 10.0 * np.sqrt(a['dx'] / a['msftx'] * a['dy'] / a['msfty'])[:, :, None] - 1e-9))
    return {'id': f'smag_conus36_step{step}',
            'description': (f'Big step {step} of the coarse-CONUS run: calculate_km_kh -> smag2d_km (km_opt 4) at RK stage 1 '
                            '(first_rk_step_part2), inputs the defor11, defor22 and defor12 that cal_deform_and_div left; '
                            'xkmh, xkhh and xkmv as dumped after phy_bc (which changes none of them on a specified '
                            'boundary: the edge ring stays 0), xkhv = 0. The bound u_max l_h is not reached at any point '
                            f'of the domain at this step ({capped} capped points; max xkmh {float(np.abs(b["xkmh"]).max()):.4g} '
                            f'm2/s against 10 l_h = {10 * a["dx"]:.4g} m2/s at m = 1). {BUILD}. Each assertion is the Linf '
                            'error over the whole folded field, bounded by 1e-9 times the field\'s largest |WRF value| over '
                            'the full domain, rel 0.'),
            'time_span': {'start': 0.0, 'end': 0.0},
            'operator_imports': imports(['stencils/wrf_avg_y_e', 'stencils/wrf_avg_x_u', 'stencils/wrf_interior_x_open',
                                         'stencils/wrf_interior_y_open']),
            'parameter_overrides': ov, 'assertions': asserts}


def qdiff_test(step):
    m = 'WRFScalarHorizontalDiffusion'
    q, d = load('diff1q', step), load('diff1', step)
    f, K, mut = ijk(q['qv']), ijk(q['xkmhd']), q['mut']
    assert np.array_equal(q['xkmhd'], d['xkhh'])      # rk_scalar_tend passes xkhh for the moisture
    geo = [d[k] for k in ('msftx', 'msfty', 'msfux', 'msfuy', 'msfvx', 'msfvy')]
    full = hdiff_numpy(f, K, mut, d['c1h'], d['c2h'], *geo, d['rdx'], d['rdy'])
    wrf = ijk(q['qv_tend_post'] - q['qv_tend_pre'])
    ff, fK, fmut = fold(f, XM, YM), fold(K, XM, YM), fold(mut, XM, YM)
    c1h, c2h = d['c1h'][KM], d['c2h'][KM]
    fgeo = [fold(d['msftx'], XM, YM), fold(d['msfty'], XM, YM), fold(d['msfux'], XS, YM), fold(d['msfuy'], XS, YM),
            fold(d['msfvx'], XM, YS), fold(d['msfvy'], XM, YS)]
    folded = hdiff_numpy(ff, fK, fmut, c1h, c2h, *fgeo, d['rdx'], d['rdy'])
    s1 = seam_mask(NF, [4, 5])
    seam = s1[:, None] | s1[None, :]
    ref, scale = expected(full, wrf, folded, seam)
    ov = {f'{m}.f': ff.tolist(), f'{m}.K': fK.tolist(), f'{m}.mut': fmut.tolist(), f'{m}.c1h': c1h.tolist(),
          f'{m}.c2h': c2h.tolist(), f'{m}.rdx': d['rdx'], f'{m}.rdy': d['rdy']}
    for n, g in zip(('msftx', 'msfty', 'msfux', 'msfuy', 'msfvx', 'msfvy'), fgeo):
        ov[f'{m}.{n}'] = g.tolist()
    return {'id': f'qv_conus36_step{step}',
            'description': (f'Big step {step} of the coarse-CONUS run: rk_scalar_tend\'s horizontal_diffusion(\'m\') of '
                            'water vapour (diff_opt 1, RK stage 1), the dumped moist_tend(P_QV) after minus before the call. '
                            'Inputs as rk_scalar_tend passed them: K = xkhh (km_opt 4\'s xkmh/Pr; the argument named xkmhd '
                            'in the routine) and mut = grid%muts, the column mass after RK stage 1\'s acoustic steps, not '
                            f'the step start\'s (FORTRAN_BUGS N140). {BUILD}. The assertion is the Linf error over the whole '
                            'folded field, bounded by 1e-9 times the largest |WRF value| over the full domain, rel 0.'),
            'time_span': {'start': 0.0, 'end': 0.0},
            'operator_imports': imports(['rules/wrf_diff_x_open', 'rules/wrf_diff_y_open', 'rules/wrf_div_x',
                                         'rules/wrf_div_y', 'stencils/wrf_avg_x_open', 'stencils/wrf_avg_y_open',
                                         'stencils/wrf_interior_x_open', 'stencils/wrf_interior_y_open']),
            'parameter_overrides': ov, 'assertions': [check(m, 'hdiff', ref, scale)]}


def write(fname, model, tests):
    p = os.path.join(COMP, fname)
    doc = json.load(open(p))
    mdl = doc['models'][model]
    ids = {t['id'] for t in tests}
    mdl['tests'] = [t for t in mdl.get('tests', []) if t['id'] not in ids] + tests
    for k, v in (('NX', NF), ('NY', NF), ('NLEV', NL)):
        doc['metaparameters'][k]['default'] = v
    with open(p, 'w') as fh:
        json.dump(doc, fh, indent=2, ensure_ascii=False)
        fh.write('\n')
    print(f'{fname}: {len(tests)} tests, {sum(len(t["assertions"]) for t in tests)} assertions')


if __name__ == '__main__':
    write('smag2d_km.esm', 'WRFSmagorinsky2DKm', [smag_test(s) for s in STEPS])
    write('scalar_horizontal_diffusion.esm', 'WRFScalarHorizontalDiffusion', [qdiff_test(s) for s in STEPS])
