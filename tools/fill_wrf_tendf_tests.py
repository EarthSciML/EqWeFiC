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
}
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


COMPONENTS = {'rayleigh_damping.esm': ('WRFRayleighDamping', rayleigh, 'ray', ['qss_open_ray', 'qss_periodic_ray'])}


def main(only=None):
    for fname, (model, fn, prefix, cases) in COMPONENTS.items():
        if only and fname not in only:
            continue
        path = os.path.join(COMP, fname)
        doc = json.load(open(path))
        m = doc['models'][model]
        tests = {t['id']: t for t in m.get('tests', [])}
        for case in cases:
            run, bx, by, cdesc = CASES[case]
            for call in CALLS:
                ov, asserts, what = fn(run, call)
                tid = f'{prefix}_{case}_step{call}'
                tests[tid] = {
                    'id': tid,
                    'description': (f'Reference: {BUILD}, {cdesc}; the \'tendf3d\' dump of big step {call} (rk_tendency\'s '
                                    f'forward step, RK stage 1): {what}. Inputs: the time-n state and coefficients '
                                    f'the routine read. Lateral rules injected: grids/wrf_arw_c {bx} along x, {by} '
                                    f'along y. Every map factor is 1. Each assertion is the Linf error over the whole '
                                    f'field, bounded by 1e-09 times the largest |WRF value| of that field. Filled by '
                                    f'tools/fill_wrf_tendf_tests.py.'),
                    'time_span': {'start': 0.0, 'end': 0.0},
                    'operator_imports': [{'ref': f'${{ESD_ROOT}}/grids/wrf_arw_c/{r}.esm',
                                          'bindings': {'NX': 10, 'NY': 9, 'NLEV': 8}} for r in rules(bx, by)],
                    'parameter_overrides': ov, 'assertions': asserts}
        m['tests'] = list(tests.values())
        with open(path, 'w') as f:
            json.dump(doc, f, indent=1)
            f.write('\n')
        print(fname, len(m['tests']), 'tests')


if __name__ == '__main__':
    main(sys.argv[2:] or None)
