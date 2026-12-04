#!/usr/bin/env python3
"""Fill the tests of the moist WRF-ARW leaves (scalar_advection.esm, moisture_coefficients.esm) from r8 WRF dumps.

usage: fill_wrf_moist_tests.py [<data-dir>]

<data-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_small_step. Its runs/qss_moist*/dumps
hold the 'moist_upd' and 'ss_prep' dumps of the ctessum-claude/WRF fork (branch earthsciml-instrumented, fb302e65;
data/eqwefic/notes/arw_moist_3d.md): the moist em_quarter_ss (the qss sounding with its qv, mp_physics 0), open x
and y, ten 12 s steps, one 'moist_upd' and one 'ss_prep' per RK stage.

This only extracts numbers. scalar_advection: the inputs are what rk_scalar_tend handed advect_scalar (the predictor's
qv, the stage-averaged ru_m, rv_m, ww_m), the expected value its advect_tend. moisture_coefficients: the input is the
same predictor qv (calc_cq reads it at the stage's start), the expected values ss_prep's cqu, cqv and its cqw, which
pg_buoy_w has overwritten with cq1 on the interior interfaces by then. The equations are hand-written; this script
never touches them. Tests are replaced by id.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fill_wrf_arw_3d_tests import NXYL, REL, check, jl  # noqa: E402

DATA = sys.argv[1] if len(sys.argv) > 1 else '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_small_step'
HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.join(HERE, '..', 'components', 'atmospheric_dynamics', 'wrf_arw_3d')

RUNS = {
    'qss_moist_adv0': 'moist_adv_opt 0 (advect_scalar in every RK stage)',
    'qss_moist': 'moist_adv_opt 1, the stock em_quarter_ss setting (advect_scalar in RK stages 1 and 2, the '
                 'positive-definite advect_scalar_pd in stage 3)',
}
BUILD = ('WRF 4.8 r8 build (gfortran -fdefault-real-8; code/.build-cache/wrf-r8-moist, ctessum-claude/WRF '
         'earthsciml-instrumented fb302e65), em_quarter_ss moist (the qss input_sounding with its qv, 14 g/kg at the '
         'ground; mp_physics 0, so qv is the only moist species), open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, '
         'time_step_sound 6, diff_opt 0, damp_opt 2, smdiv 0.1, emdiv 0.01')
# (run, call): calls are RK stages, 3 per step
ADV = [('qss_moist_adv0', 1), ('qss_moist_adv0', 3), ('qss_moist_adv0', 17), ('qss_moist_adv0', 30),
       ('qss_moist', 2), ('qss_moist', 29)]
CQ = [('qss_moist', 1), ('qss_moist', 17), ('qss_moist', 30)]
TOL = ('Each Linf assertion is the error over the whole field, bounded by %g times the largest |WRF value| of that '
       'field (the rel 1e-9 convention for double-precision references, applied to the field).' % REL)


def load(run, name, call):
    v = json.load(open(f'{DATA}/runs/{run}/dumps/esm_dump_{name}_{call}.json'))['vars']

    def A(k):
        x = v[k]
        a = np.array(x['data'], dtype=float)
        return a.reshape(x['shape'], order='F') if x['shape'] else a.ravel()[0]
    return A


def stage(call):
    step, k = divmod(call - 1, 3)
    return f'RK stage {k + 1} of step {step + 1}'


def imports(names):
    return [{'ref': '${ESD_ROOT}/grids/wrf_arw_c/' + r + '.esm',
             'bindings': {'NX': NXYL[0], 'NY': NXYL[1], 'NLEV': NXYL[2]}} for r in names]


def advection(run, call):
    M = load(run, 'moist_upd', call)
    assert int(M('rk_step')) == call - 3 * ((call - 1) // 3)
    if run == 'qss_moist':
        assert int(M('rk_step')) < 3, 'advect_scalar_pd is not this component'
    m = 'WRFScalarAdvection'
    ov = {f'{m}.q': jl(M('q_star_qv')), f'{m}.ru': jl(M('ru_m')), f'{m}.rv': jl(M('rv_m')), f'{m}.ww': jl(M('ww_m'))}
    ov.update({f'{m}.{k}': jl(M(k)) for k in ['rdnw', 'fnm', 'fnp', 'msftx']})
    ov.update({f'{m}.{k}': float(M(k)) for k in ['rdx', 'rdy']})
    ov.update({f'{m}.{k}': 1.0 for k in ('open_xs', 'open_xe', 'open_ys', 'open_ye')})
    asserts = [check(m, 'adv_q', 'x,y,l', M('advect_tend_qv'), 0.0)]
    what = ('rk_scalar_tend\'s advect_scalar on qv: its inputs the predictor qv (moist) and the stage-averaged mass '
            'fluxes ru_m, rv_m, ww_m, its output advect_tend')
    return ov, asserts, what, ['rules/wrf_adv5_x_open', 'rules/wrf_adv5_y_open', 'rules/wrf_adv3_lev']


# interior interfaces checked point by point: cqw is set by calc_cq on k = 2..NLEV only
POINTS = [(1, 1, 2), (4, 5, 2), (10, 9, 3), (7, 2, 5), (3, 8, 8), (10, 1, 8)]


def coefficients(run, call):
    M = load(run, 'moist_upd', call)
    P = load(run, 'ss_prep', call)
    m = 'WRFMoistureCoefficients'
    ov = {f'{m}.q_tot': jl(M('q_star_qv'))}
    ov.update({f'{m}.{k}': float(P(k)) for k in ['cf1', 'cf2', 'cf3']})
    asserts = [check(m, 'cqu', 'xs,y,l', P('cqu'), 0.0), check(m, 'cqv', 'x,ys,l', P('cqv'), 0.0)]
    cq1 = P('cqw')  # (i, k, j), k on the interfaces
    for i, j, k in POINTS:
        e = float(cq1[i - 1, k - 1, j - 1])
        asserts.append({'variable': f'{m}.cq1[{i},{j},{k}]', 'time': 0.0, 'expected': e,
                        'tolerance': {'abs': 0.0, 'rel': REL}})
    what = ('calc_cq on the predictor qv (moist at the stage\'s start, the moist_upd dump\'s q_star_qv); expected '
            'ss_prep\'s cqu and cqv over the whole field and its cqw (= cq1 after pg_buoy_w) at six interior '
            'interfaces, points (i, j, k) %s' % ', '.join(str(p) for p in POINTS))
    return ov, asserts, what, ['stencils/wrf_avg_x_open', 'stencils/wrf_avg_y_open', 'stencils/wrf_mid_lev_mass']


COMPONENTS = {
    'scalar_advection.esm': ('WRFScalarAdvection', advection, 'adv', ADV),
    'moisture_coefficients.esm': ('WRFMoistureCoefficients', coefficients, 'cq', CQ),
}


def main():
    for fname, (model, fn, prefix, cases) in COMPONENTS.items():
        path = os.path.join(COMP, fname)
        doc = json.load(open(path))
        tests = {t['id']: t for t in doc['models'][model].get('tests', [])}
        for run, call in cases:
            ov, asserts, what, rules = fn(run, call)
            tid = f'{prefix}_{run}_call{call}'
            tests[tid] = {
                'id': tid,
                'description': (f'Reference: {BUILD}, {RUNS[run]}; dump call {call} = {stage(call)}; {what}. '
                                f'Lateral rules injected: grids/wrf_arw_c open along x and y. Every map factor is 1. '
                                f'{TOL} Filled by tools/fill_wrf_moist_tests.py.'),
                'time_span': {'start': 0.0, 'end': 0.0},
                'operator_imports': imports(rules),
                'parameter_overrides': ov,
                'assertions': asserts,
            }
        doc['models'][model]['tests'] = list(tests.values())
        json.dump(doc, open(path, 'w'), indent=1)
        open(path, 'a').write('\n')
        print(fname, len(tests), 'tests')


SPLIT_DOC = os.path.join(HERE, '..', 'couplings', 'eqweather_moist_ideal_split_open.esm')


def main_split():
    """The moist split document's tests: fill_wrf_acoustic_tests.split_test on the qss_moist_adv0 run (damp_opt 2, so
    its Rayleigh terms are taken out of WRF's sums as in the dry qss_open_ray tests), with the coupled qv as a state, plus
    the moisture coefficients against ss_prep."""
    import fill_wrf_acoustic_tests as fa
    fa.SPLIT_CASES['qss_moist_ray'] = ('qss_moist_adv0', 1.0, BUILD.split('), ', 1)[1] + ', moist_adv_opt 0')
    doc = json.load(open(SPLIT_DOC))
    m = doc['models']['SplitTests']
    tests = {t['id']: t for t in m.get('tests', [])}
    for stage in (1, 2, 3):
        t = fa.split_test('qss_moist_ray', stage, moist=True)
        P = load('qss_moist_adv0', 'ss_prep', stage)
        # WRF's t_base is the DRY theta perturbation: module_initialize_ideal sets it (line 1613) before converting t to
        # theta_m (line 1763), so the Rayleigh damping relaxes theta_m toward a dry reference (FORTRAN_BUGS B40)
        P1, M1 = load('qss_moist_adv0', 'ss_prep', 1), load('qss_moist_adv0', 'moist_upd', 1)
        t0, rvovrd = 300.0, 461.6 / 287.0
        t_dry = (P1('t_1')[0, :, 0] + t0) / (1.0 + rvovrd * M1('q_star_qv')[0, :, 0]) - t0
        t['parameter_overrides']['EqWeatherDryIdealSplit.t_base'] = t_dry.tolist()
        t['assertions'] += [check('Mc', 'cqu', 'xs,y,l', P('cqu'), 0.0), check('Mc', 'cqv', 'x,ys,l', P('cqv'), 0.0)]
        t['description'] = (t['description'].replace('code/.build-cache/wrf-r8-tendf, ctessum-claude/WRF earthsciml-instrumented 380e4cf8',
                                                     'code/.build-cache/wrf-r8-moist, ctessum-claude/WRF earthsciml-instrumented fb302e65')
                            .replace('tools/fill_wrf_acoustic_tests.py.', 'tools/fill_wrf_moist_tests.py.')
                            + ' Moist: the coupled qv state is (c1h mut + c2h) times the moist_upd dump\'s predictor q_star_qv, and '
                              'the moisture coefficients Mc.cqu, Mc.cqv are also asserted against ss_prep\'s. t_base is '
                              'WRF\'s, the DRY theta perturbation of the initial sounding (FORTRAN_BUGS B40).')
        tests[t['id']] = t
    m['tests'] = list(tests.values())
    json.dump(doc, open(SPLIT_DOC, 'w'), indent=1)
    open(SPLIT_DOC, 'a').write('\n')
    print('moist split', len(tests), 'tests')


if __name__ == '__main__':
    main() if sys.argv[2:] != ['split'] else main_split()
