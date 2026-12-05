#!/usr/bin/env python3
"""Fill the tests of the positive-definite scalar advection (scalar_advection_pd.esm) from r8 WRF dumps.

usage: fill_wrf_pd_tests.py [<data-dir>]

<data-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_small_step. Its runs/qss_moist*/dumps
hold the 'moist_upd' dumps of the ctessum-claude/WRF fork (branch earthsciml-instrumented, fb302e65): one per RK stage,
with what rk_scalar_tend handed the advection routine and its advect_tend. moist_adv_opt = 1, so the RK stage-3 dumps
are advect_scalar_pd's (data/eqwefic/notes/arw_moist_3d.md).

This only extracts numbers. The inputs are the predictor qv (q_star_qv), the step's starting qv (q_n_qv) and coupled qv
((c1h mub + c2h) + c1h mu_1) q_n as WRF's ph_low forms it, the stage-averaged ru_m, rv_m, ww_m, muts, and dt_rk (the
full step in stage 3); the expected value is advect_tend. The equations are hand-written; this script never touches
them. Tests are replaced by id.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fill_wrf_arw_3d_tests import check, jl  # noqa: E402
from fill_wrf_moist_tests import BUILD, COMP, TOL, imports, stage  # noqa: E402
import fill_wrf_moist_tests as fm  # noqa: E402

DATA = sys.argv[1] if len(sys.argv) > 1 else fm.DATA
fm.DATA = DATA

RUNS = {
    'qss_moist': 'moist_adv_opt 1 (advect_scalar_pd in RK stage 3); qv stays positive, so the limiter never acts and the '
                 'stage-3 tendency differs from advect_scalar\'s only on the edge cells, whose outflow form reads q^n',
    'qss_moist_pdlim': 'moist_adv_opt 1, the qss sounding with qv set to 0 above 3 km (runs/qss_moist_pdlim/input_sounding), '
                       'so the third-order vertical flux undershoots at the moisture top and the limiter acts on 219-341 '
                       'cells of every stage-3 call (data/eqwefic/arw_moist/pd_check.py)',
    'qss_rot_moist': 'moist_adv_opt 1 as qss_moist (the limiter never acts), initialised by ideal.exe with ESM_IDEAL_ROT set (data/eqwefic/wrf_small_step/'
                     'run_rot.sh): smooth NON-UNIFORM conformal map factors (msftx = msfty from 0.95 to 1.047, each at its '
                     'own staggered point), a varying Coriolis pair and a grid rotation'
}
CASES = [('qss_moist', 3), ('qss_moist', 30), ('qss_moist_pdlim', 3), ('qss_moist_pdlim', 15), ('qss_moist_pdlim', 30),
         ('qss_rot_moist', 3), ('qss_rot_moist', 30)]
OPS = ['stencils/wrf_flux_x_open', 'stencils/wrf_flux_y_open', 'stencils/wrf_flux_lev',
       'stencils/wrf_upwind_x_open', 'stencils/wrf_upwind_y_open', 'stencils/wrf_upwind_lev',
       'stencils/wrf_avg_x_open', 'stencils/wrf_avg_y_open', 'stencils/wrf_avg_x_2d_open', 'stencils/wrf_avg_y_2d_open',
       'stencils/wrf_avg_x_u', 'stencils/wrf_avg_y_v', 'stencils/wrf_avg_lev',
       'stencils/wrf_interior_x_open', 'stencils/wrf_interior_y_open',
       'rules/wrf_div_x', 'rules/wrf_div_y', 'rules/wrf_diff_lev', 'rules/wrf_diff_x_open', 'rules/wrf_diff_y_open']


def advection_pd(run, call):
    M = fm.load(run, 'moist_upd', call)
    assert int(M('rk_step')) == 3 and int(M('moist_adv_opt')) == 1, 'only RK stage 3 of moist_adv_opt 1 is advect_scalar_pd'
    m = 'WRFScalarAdvectionPD'
    c1, c2, mub, mu1, qn = M('c1h'), M('c2h'), M('mub'), M('mu_1'), M('q_n_qv')  # qn is (i, k, j)
    Qn = ((c1[None, :, None] * mub[:, None, :] + c2[None, :, None]) + c1[None, :, None] * mu1[:, None, :]) * qn
    ov = {f'{m}.q': jl(M('q_star_qv')), f'{m}.q_n': jl(qn), f'{m}.Q_n': jl(Qn),
          f'{m}.ru': jl(M('ru_m')), f'{m}.rv': jl(M('rv_m')), f'{m}.ww': jl(M('ww_m'))}
    ov.update({f'{m}.{k}': jl(M(d)) for k, d in [('mut', 'muts'), ('c1h', 'c1h'), ('c2h', 'c2h'), ('rdnw', 'rdnw'),
                                                ('fnm', 'fnm'), ('fnp', 'fnp'), ('msftx', 'msftx'), ('msfty', 'msfty')]})
    ov.update({f'{m}.{k}': float(M(d)) for k, d in [('rdx', 'rdx'), ('rdy', 'rdy'), ('dt', 'dt_rk')]})
    ov.update({f'{m}.{k}': 1.0 for k in ('open_xs', 'open_xe', 'open_ys', 'open_ye')})
    asserts = [check(m, 'adv_q', 'x,y,l', M('advect_tend_qv'), 0.0)]
    what = ('rk_scalar_tend\'s advect_scalar_pd on qv: its inputs the predictor qv (scalar), the step\'s starting qv '
            '(scalar_old) and coupled qv, the stage-averaged mass fluxes ru_m, rv_m, ww_m, muts and dt; its output advect_tend')
    return ov, asserts, what


def main():
    model = 'WRFScalarAdvectionPD'
    path = os.path.join(COMP, 'scalar_advection_pd.esm')
    doc = json.load(open(path))
    tests = {t['id']: t for t in doc['models'][model].get('tests', [])}
    for run, call in CASES:
        if fm.FILL_RUNS and run not in fm.FILL_RUNS:
            continue
        ov, asserts, what = advection_pd(run, call)
        tid = f'adv_pd_{run}_call{call}'
        tests[tid] = {
            'id': tid,
            'description': (f'Reference: {BUILD}, {RUNS[run]}; dump call {call} = {stage(call)}; {what}. '
                            f'Operators injected: grids/wrf_arw_c open along x and y. ' + ('The map factors are non-uniform (0.95 to 1.05, conformal), the size of the 36 km CONUS Lambert grid\'s, so every '
                            'map-factor term is exercised. ' if 'rot' in run else 'Every map factor is 1. ')
                            + f'{TOL} Filled by tools/fill_wrf_pd_tests.py.'),
            'time_span': {'start': 0.0, 'end': 0.0},
            'operator_imports': imports(OPS),
            'parameter_overrides': ov,
            'assertions': asserts,
        }
    doc['models'][model]['tests'] = list(tests.values())
    json.dump(doc, open(path, 'w'), indent=2)
    open(path, 'a').write('\n')
    print(path, len(tests), 'tests')


if __name__ == '__main__':
    main()
