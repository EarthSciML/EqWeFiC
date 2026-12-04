#!/usr/bin/env python3
"""Fill the inline tests of components/atmospheric_dynamics/wrf_arw_3d/terrain_lower_boundary.esm from r8 WRF dumps.

usage: fill_wrf_terrain_lbc_tests.py [<data-dir>]

<data-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_terrain. Its runs/<case>/dumps hold
the 'ss_prep' and 'small_step' dumps of the ctessum-claude/WRF fork (cf092a53, code/.build-cache/wrf-r8-terrain; see
data/eqwefic/notes/arw_terrain_3d.md). This only extracts numbers; the component's equations are hand-written.

Two kinds of test, one for each place WRF writes the kinematic ground w:
  set_w_surface (module_bc_em.F; start_em, and after every step in solve_em): the uncoupled w(1) of the time-level
    state from the uncoupled u, v. Inputs u_1, v_1 of the 'ss_prep' dump of RK stage 1 of a step; expected its w_1
    at k = 1 (the dump is taken after the step-start set_w_surface has run).
  advance_w (module_small_step_em.F): the coupled small-step perturbation W''(1) from U'', V''. Inputs the 'small_step'
    dump's uv_u, uv_v (U'', V'' after advance_uv); expected its w_w at k = 1 (W'' after advance_w).
Tests are replaced by id.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fill_wrf_arw_3d_tests import NXYL, REL, check, jl, rules  # noqa: E402

DATA = sys.argv[1] if len(sys.argv) > 1 else '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_terrain'
HERE = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(HERE, '..', 'components', 'atmospheric_dynamics', 'wrf_arw_3d', 'terrain_lower_boundary.esm')
M = 'WRFTerrainLowerBoundary'
BUILD = 'WRF 4.8 r8 build (gfortran -fdefault-real-8; code/.build-cache/wrf-r8-terrain, ctessum-claude/WRF cf092a53)'
CASES = {
    'hill2d': ('hill2d_nd', 'em_hill2d_x (ideal_case 1: ht = 100 m/(1 + ((i - icm)/5)^2), 50 to 100 m over the '
               'domain; the 2-D case run with NY 9 identical rows) with open x AND y, hybrid_opt 2, NX 10, NY 9, NLEV 8, '
               'dx 2 km, dt 20 s, diff_opt 0, damp_opt 0; v = 0, so only the x slope term is non-zero'),
    'hill3d': ('hill3d_nd', 'em_quarter_ss made dry over an isolated 3-D bell-shaped hill (ESM_IDEAL_HILL=500: ht = '
               '500 m/(1 + r^2/(2 dx)^2)^1.5, 10 to 500 m), hybrid_opt 2, open x and y, NX 10, NY 9, NLEV 8, dx 2 km, '
               'dt 12 s, diff_opt 0, damp_opt 0; both slope terms are non-zero'),
}
STEP_CALLS = [1, 4, 7]  # 'ss_prep' calls of RK stage 1 of steps 1, 2, 3
SS_CALLS = [3, 8, 13]  # small steps (step 1 stage 2 substep 2, stage 3 substep 4; step 2 stage 2 substep 2)
EXTRA = ['rules/wrf_diff_x_2d_open', 'rules/wrf_diff_y_2d_open', 'stencils/wrf_avg_x_u_2d', 'stencils/wrf_avg_y_v_2d']


def load(run, name, call):
    v = json.load(open(f'{DATA}/runs/{run}/dumps/esm_dump_{name}_{call}.json'))['vars']

    def A(k):
        x = v[k]
        a = np.array(x['data'], dtype=float)
        return a.reshape(x['shape'], order='F') if x['shape'] else a.ravel()[0]
    return A


def common(P):
    ov = {f'{M}.{k}': jl(P(k)) for k in ['ht', 'msftx', 'msfty']}
    ov.update({f'{M}.{k}': float(P(k)) for k in ['rdx', 'rdy', 'cf1', 'cf2', 'cf3']})
    dnw = np.asarray(P('dnw'))
    dn_top = 1.0 / float(P('rdn')[-2])
    ov[f'{M}.cfn'] = (0.5 * dnw[-1] + dn_top) / dn_top
    ov[f'{M}.cfn1'] = -0.5 * dnw[-1] / dn_top
    return ov


def zeros_like(a):
    return np.zeros_like(np.asarray(a, dtype=float))


def test(case, kind, call):
    run, cdesc = CASES[case]
    if kind == 'sws':
        P = load(run, 'ss_prep', call)
        ov = common(P)
        u, v = P('u_1'), P('v_1')
        ov.update({f'{M}.u': jl(u), f'{M}.v': jl(v), f'{M}.U': jl(zeros_like(u)), f'{M}.V': jl(zeros_like(v))})
        asserts = [check(M, 'w_sfc', 'x,y', P('w_1')[:, 0, :], 0.0)]
        where = (f'set_w_surface: inputs u_1, v_1 of the \'ss_prep\' dump of RK stage 1 of step {(call - 1) // 3 + 1} '
                 f'(call {call}); expected its w_1 at k = 1. U and V are 0 (W_sfc is not asserted)')
    else:
        step = 1 if call <= 10 else 2
        stage = 2 if call in (2, 3, 4, 12, 13, 14) else (1 if call in (1, 11) else 3)
        P = load(run, 'ss_prep', 3 * (step - 1) + stage)
        Q = load(run, 'small_step', call)
        ov = common(P)
        U, V = Q('uv_u'), Q('uv_v')
        ov.update({f'{M}.U': jl(U), f'{M}.V': jl(V), f'{M}.u': jl(zeros_like(U)), f'{M}.v': jl(zeros_like(V))})
        asserts = [check(M, 'W_sfc', 'x,y', Q('w_w')[:, 0, :], 0.0)]
        where = (f'advance_w: inputs U\'\', V\'\' (uv_u, uv_v) of the \'small_step\' dump of acoustic substep {call} '
                 f'(step {step}, RK stage {stage}); expected its w_w (W\'\') at k = 1. u and v are 0 (w_sfc is not '
                 f'asserted)')
    tid = f'lbc_{kind}_{case}_{call}'
    return {'id': tid,
            'description': (f'Reference: {BUILD}, {cdesc}; {where}. Every map factor is 1. The assertion is the Linf '
                            f'error over the field, bounded by {REL:g} times its largest |WRF value|. Filled by '
                            f'tools/fill_wrf_terrain_lbc_tests.py.'),
            'time_span': {'start': 0.0, 'end': 1.0},
            'operator_imports': [{'ref': '${ESD_ROOT}/grids/wrf_arw_c/' + r + '.esm',
                                  'bindings': {'NX': NXYL[0], 'NY': NXYL[1], 'NLEV': NXYL[2]}}
                                 for r in rules('open', 'open') + EXTRA],
            'parameter_overrides': ov, 'assertions': asserts}


def main():
    doc = json.load(open(PATH))
    m = doc['models'][M]
    tests = {t['id']: t for t in m.get('tests', [])}
    for case in CASES:
        for call in STEP_CALLS:
            t = test(case, 'sws', call)
            tests[t['id']] = t
        for call in SS_CALLS:
            t = test(case, 'aw', call)
            tests[t['id']] = t
    m['tests'] = list(tests.values())
    with open(PATH, 'w') as f:
        json.dump(doc, f, indent=1)
        f.write('\n')
    print(PATH, len(m['tests']), 'tests')


if __name__ == '__main__':
    main()
