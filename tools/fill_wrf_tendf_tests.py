#!/usr/bin/env python3
"""Fill the tests of the frozen (once-per-step) large-step terms of components/atmospheric_dynamics/wrf_arw_3d from
r8 WRF 'tendf3d' dumps.

usage: fill_wrf_tendf_tests.py [<data-dir>] [<component file> ...]

<data-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_small_step. Its runs/<case>/dumps hold
the 'tendf3d' dumps of the ctessum-claude/WRF fork (branch earthsciml-instrumented, 380e4cf8; data/eqwefic/notes/
wrf_bdy_damp_diff.md): rk_tendency's forward step (RK stage 1 of each big step), the time-n state and coefficients
the *_tendf terms read and what each process adds (after minus before). This only extracts numbers; tests are
replaced by id.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fill_wrf_arw_3d_tests import check, jl, rules  # noqa: E402

DATA = sys.argv[1] if len(sys.argv) > 1 else '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_small_step'
HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.join(HERE, '..', 'components', 'atmospheric_dynamics', 'wrf_arw_3d')
BUILD = ('WRF 4.8 r8 build (gfortran -fdefault-real-8; code/.build-cache/wrf-r8-tendf, ctessum-claude/WRF '
         'earthsciml-instrumented 380e4cf8)')
CASES = {  # id stem: (run, x family, y family, description)
    'qss_open_ray': ('qss_open_ray', 'open', 'open',
                     'em_quarter_ss made dry (qv 0 in the sounding; warm bubble in a sheared sounding) with open x and y, '
                     'NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, damp_opt 2 (dampcoef 0.003 1/s, zdamp 5 km), diff_opt 0'),
    'qss_periodic_ray': ('qss_periodic_ray', 'periodic', 'periodic',
                         'em_quarter_ss made dry with periodic x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, damp_opt 2 '
                         '(dampcoef 0.003 1/s, zdamp 5 km), diff_opt 0'),
    'qss_open_diff1': ('qss_open_diff1', 'open', 'open',
                       'em_quarter_ss made dry with open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, diff_opt 1, km_opt 1 '
                       '(khdif = kvdif = 500 m2/s), bl_pbl_physics 0, damp_opt 0'),
    'qss_periodic_diff1': ('qss_periodic_diff1', 'periodic', 'periodic',
                           'em_quarter_ss made dry with periodic x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, diff_opt 1, '
                           'km_opt 1 (khdif = kvdif = 500 m2/s), bl_pbl_physics 0, damp_opt 0'),
    'qss_xper_diff1': ('qss_xper_diff1', 'periodic', 'open',
                       'em_quarter_ss made dry with periodic x and open y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, diff_opt 1, '
                       'km_opt 1 (khdif = kvdif = 500 m2/s), bl_pbl_physics 0, damp_opt 0'),
    'hill2d_full': ('hill2d_full', 'open', 'open',
                    'em_hill2d_x (10 m/s over a bell-shaped ridge, ht = 100 m/(1 + ((i - icm)/5)^2), 50 to 100 m; the 2-D '
                    'case run with NY 9 identical rows) with open x AND y, hybrid_opt 2, NX 10, NY 9, NLEV 8, dx 2 km, '
                    'dt 20 s, ztop 30 km, damp_opt 2 (dampcoef 0.003 1/s, zdamp 10 km), diff_opt 1, km_opt 1 (khdif = '
                    'kvdif = 500 m2/s)'),
    'hill3d_full': ('hill3d_full', 'open', 'open',
                    'em_quarter_ss made dry over an isolated 3-D bell-shaped hill (ESM_IDEAL_HILL=500: ht = 500 m/(1 + '
                    'r^2/(2 dx)^2)^1.5, 10 to 500 m), hybrid_opt 2, open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, '
                    'damp_opt 2 (dampcoef 0.003 1/s, zdamp 5 km), diff_opt 1, km_opt 1 (khdif = kvdif = 500 m2/s)'),
    'qss_rot_diff1': ('qss_rot_open_diff1', 'open', 'open',
                      'em_quarter_ss made dry with open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, diff_opt 1, km_opt 1 '
                      '(khdif = kvdif = 500 m2/s), bl_pbl_physics 0, damp_opt 0, initialised by ideal.exe with ESM_IDEAL_ROT '
                      'set (data/eqwefic/wrf_small_step/run_rot.sh): smooth NON-UNIFORM conformal map factors (msftx = msfty '
                      'from 0.95 to 1.047, each at its own staggered point), a varying Coriolis pair and a grid rotation'),
}
ROT = ('qss_rot_diff1',)
TERRAIN_BUILD = ('WRF 4.8 r8 build (gfortran -fdefault-real-8; code/.build-cache/wrf-r8-terrain, ctessum-claude/WRF '
                 'earthsciml-instrumented 380e4cf8 plus the ESM_IDEAL_HILL initialisation, cf092a53)')
ONLY_CASES = os.environ.get('FILL_CASES', '').split(',') if os.environ.get('FILL_CASES') else None
CALLS = [1, 5, 10]  # big steps 1, 5 and 10 (the tendf3d dump is written once per big step)


def load(run, call):
    v = json.load(open(f'{DATA}/runs/{run}/dumps/esm_dump_tendf3d_{call}.json'))['vars']

    def A(k):
        x = v[k]
        a = np.array(x['data'], dtype=float)
        return a.reshape(x['shape'], order='F') if x['shape'] else a.ravel()[0]
    return A


def rayleigh(run, call):
    D = load(run, call)
    m = 'WRFRayleighDamping'
    ov = {f'{m}.{k}': jl(D(d)) for k, d in [('u', 'u'), ('v', 'v'), ('w', 'w'), ('theta_p', 't'), ('ph', 'ph'),
                                             ('phb', 'phb'), ('mut', 'mut'), ('muu', 'muu'), ('muv', 'muv'),
                                             ('c1h', 'c1h'), ('c2h', 'c2h'), ('c1f', 'c1f'), ('c2f', 'c2f'),
                                             ('u_base', 'u_base'), ('v_base', 'v_base'), ('t_base', 't_base'),
                                             ('z_base', 'z_base'), ('msfuy', 'msfuy'), ('msfvx', 'msfvx'),
                                             ('msfty', 'msfty')]}
    ov.update({f'{m}.dampcoef': float(D('dampcoef')), f'{m}.zdamp': float(D('zdamp'))})
    asserts = [check(m, 'ray_u', 'xs,y,l', D('ray_u'), 0.0), check(m, 'ray_v', 'x,ys,l', D('ray_v'), 0.0),
               check(m, 'ray_w', 'x,y,ln', D('ray_w'), 0.0), check(m, 'ray_t', 'x,y,l', D('ray_t'), 0.0)]
    what = 'rk_rayleigh_damp, the dumped ru/rv/rw/t_tendf after minus before the call'
    return ov, asserts, what


def diffusion(run, call):
    D = load(run, call)
    m = 'WRFConstantKDiffusion'
    ov = {f'{m}.{k}': jl(D(d)) for k, d in [('u', 'u'), ('v', 'v'), ('w', 'w'), ('theta_p', 't'), ('t_init', 't_init'),
                                             ('mut', 'mut'), ('muu', 'muu'), ('muv', 'muv'), ('alt', 'alt'),
                                             ('xkmhd', 'xkmhd'), ('xkhh', 'xkhh'), ('u_base', 'u_base'),
                                             ('v_base', 'v_base'), ('c1h', 'c1h'), ('c2h', 'c2h'), ('c1f', 'c1f'),
                                             ('c2f', 'c2f'), ('rdn', 'rdn'), ('rdnw', 'rdnw'), ('msftx', 'msftx'),
                                             ('msfty', 'msfty'), ('msfux', 'msfux'), ('msfuy', 'msfuy'),
                                             ('msfvx', 'msfvx'), ('msfvy', 'msfvy')]}
    ov.update({f'{m}.kvdif': float(D('kvdif')), f'{m}.rdx': float(D('rdx')), f'{m}.rdy': float(D('rdy'))})
    vd = D('vdiff_v').copy()
    if bool(D('periodic_y')):
        # WRF's vertical_diffusion_v stops at jde-1 whatever the boundary, so with periodic y it leaves the last v row
        # (the duplicate of row 1, which the periodic boundary condition overwrites) untendered; the component diffuses
        # it as the row it duplicates.  Assert WRF's row 1 there.
        vd[:, :, -1] = vd[:, :, 0]
    # Floor of each bound: the largest |value| the term takes over the ten dumped steps, so a term that is still
    # round-off at step 1 (u = u_base, w = 0 before the bubble moves anything) is bounded at the scale it reaches.
    run_max = {k: max(float(np.abs(load(run, c)(k)).max()) for c in range(1, 11))
               for k in ('hdiff_u', 'hdiff_v', 'hdiff_w', 'hdiff_t', 'vdiff_u', 'vdiff_v', 'vdiff_w', 'vdiff_t')}
    asserts = [check(m, 'hdiff_u', 'xs,y,l', D('hdiff_u'), run_max['hdiff_u']),
               check(m, 'hdiff_v', 'x,ys,l', D('hdiff_v'), run_max['hdiff_v']),
               check(m, 'hdiff_w', 'x,y,ln', D('hdiff_w'), run_max['hdiff_w']),
               check(m, 'hdiff_t', 'x,y,l', D('hdiff_t'), run_max['hdiff_t']),
               check(m, 'vdiff_u', 'xs,y,l', D('vdiff_u'), run_max['vdiff_u']),
               check(m, 'vdiff_v', 'x,ys,l', vd, run_max['vdiff_v']),
               check(m, 'vdiff_w', 'x,y,ln', D('vdiff_w'), run_max['vdiff_w']),
               check(m, 'vdiff_t', 'x,y,l', D('vdiff_t'), run_max['vdiff_t'])]
    what = ('diff_opt 1: horizontal_diffusion (u, v, w), horizontal_diffusion_3dmp (theta - t_init), vertical_diffusion_u, '
            'vertical_diffusion_v, vertical_diffusion (w) and vertical_diffusion_3dmp (theta - t_init), the dumped '
            'ru/rv/rw/t_tendf after minus before the horizontal calls (hdiff_*) and the vertical calls (vdiff_*); each '
            'bound is 1e-9 times the larger of the field\'s largest |WRF value| at this step and over the ten steps of '
            'the run')
    if bool(D('periodic_y')):
        what += ('; vdiff_v on the last v row is asserted equal to row 1, which it duplicates under periodic y '
                 '(WRF leaves that row to the periodic boundary condition)')
    return ov, asserts, what


def diffusion_rules(bx, by):
    r = 'rules/'
    s = 'stencils/'
    return [r + f'wrf_diff_y_u_{by}', r + f'wrf_diff_x_v_{bx}', r + f'wrf_diff_x_w_{bx}', r + f'wrf_diff_y_w_{by}',
            r + 'wrf_div_y_u', r + 'wrf_div_x_v', r + 'wrf_div_x_w', r + 'wrf_div_y_w', r + 'wrf_diff_lev_u',
            r + 'wrf_diff_lev_v', r + 'wrf_diff_lev_nodes_u', r + 'wrf_diff_lev_nodes_v', s + 'wrf_mid_lev_mass',
            s + f'wrf_avg_y_u_2d_{by}', s + f'wrf_avg_x_v_2d_{bx}'] + interior('x', bx) + interior('y', by)


def interior(ax, bc):
    """wrf_interior_{x,y}: the periodic twin is one file; the open one is four overloads scoped by operand shape
    (mass, u, v, w; ESD PR #80 review), all of which an open-boundary consumer imports."""
    s = 'stencils/'
    if bc == 'periodic':
        return [s + f'wrf_interior_{ax}_periodic']
    return [s + f'wrf_interior_{ax}{t}_open' for t in ('', '_u', '_v', '_w')]


COMPONENTS = {'rayleigh_damping.esm': ('WRFRayleighDamping', rayleigh, 'ray', ['qss_open_ray', 'qss_periodic_ray', 'hill2d_full', 'hill3d_full']),
              'constant_k_diffusion.esm': ('WRFConstantKDiffusion', diffusion, 'diff1',
                                           ['qss_open_diff1', 'qss_periodic_diff1', 'qss_xper_diff1', 'hill2d_full',
                                            'hill3d_full', 'qss_rot_diff1'])}
EXTRA_RULES = {'constant_k_diffusion.esm': diffusion_rules}


def main(only=None):
    for fname, (model, fn, prefix, cases) in COMPONENTS.items():
        if only and fname not in only:
            continue
        path = os.path.join(COMP, fname)
        doc = json.load(open(path))
        m = doc['models'][model]
        tests = {t['id']: t for t in m.get('tests', [])}
        for case in cases:
            if ONLY_CASES and case not in ONLY_CASES:
                continue
            run, bx, by, cdesc = CASES[case]
            for call in CALLS:
                ov, asserts, what = fn(run, call)
                tid = f'{prefix}_{case}_step{call}'
                tests[tid] = {
                    'id': tid,
                    'description': (f'Reference: {TERRAIN_BUILD if case.startswith("hill") else BUILD}, {cdesc}; the \'tendf3d\' dump of big step {call} (rk_tendency\'s '
                                    f'forward step, RK stage 1): {what}. Inputs: the time-n state and coefficients '
                                    f'the routine read. Lateral rules injected: grids/wrf_arw_c {bx} along x, {by} '
                                    f'along y. ' + ('The map factors are non-uniform (0.95 to 1.05, conformal), the size of the 36 km '
                                                    'CONUS Lambert grid\'s, so every map-factor term is exercised.' if case in ROT
                                                    else 'Every map factor is 1.') + ' Each assertion is the Linf error over the whole '
                                    f'field, bounded by 1e-09 times the largest |WRF value| of that field. Filled by '
                                    f'tools/fill_wrf_tendf_tests.py.'),
                    'time_span': {'start': 0.0, 'end': 0.0},
                    'operator_imports': [{'ref': f'${{ESD_ROOT}}/grids/wrf_arw_c/{r}.esm',
                                          'bindings': {'NX': 10, 'NY': 9, 'NLEV': 8}}
                                         for r in rules(bx, by) + EXTRA_RULES.get(fname, lambda a, b: [])(bx, by)],
                    'parameter_overrides': ov, 'assertions': asserts}
        m['tests'] = list(tests.values())
        with open(path, 'w') as f:
            json.dump(doc, f, indent=1)
            f.write('\n')
        print(fname, len(m['tests']), 'tests')


if __name__ == '__main__':
    main(sys.argv[2:] or None)
