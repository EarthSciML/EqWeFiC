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
    'qss_mp6': 'mp_physics 6 (WSM6: qv, qc, qr, qi, qs, qg), moist_adv_opt 0, 120 s',
    'qss_mp6_long': 'mp_physics 6 (WSM6), moist_adv_opt 0, run for 30 minutes so that the storm has every hydrometeor',
    'qss_rot_moist': 'moist_adv_opt 1 as qss_moist, initialised by ideal.exe with ESM_IDEAL_ROT set (data/eqwefic/wrf_small_step/'
                     'run_rot.sh): smooth NON-UNIFORM conformal map factors (msftx = msfty from 0.95 to 1.047, each at its '
                     'own staggered point), a varying Coriolis pair and a grid rotation',
}
BUILD_MP6 = ('WRF 4.8 r8 build (gfortran -fdefault-real-8; code/.build-cache/wrf-r8-mp6, ctessum-claude/WRF '
             'earthsciml-instrumented 735351d8, the build with the mp3d and mp3d_out dumps of the microphysics step), em_quarter_ss moist (the qss '
             'input_sounding with its qv), open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, time_step_sound 6, '
             'diff_opt 0, damp_opt 2, smdiv 0.1, emdiv 0.01')


def build(run):
    return BUILD_MP6 if 'mp6' in run else BUILD
BUILD = ('WRF 4.8 r8 build (gfortran -fdefault-real-8; code/.build-cache/wrf-r8-moist, ctessum-claude/WRF '
         'earthsciml-instrumented fb302e65), em_quarter_ss moist (the qss input_sounding with its qv, 14 g/kg at the '
         'ground; mp_physics 0, so qv is the only moist species), open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, '
         'time_step_sound 6, diff_opt 0, damp_opt 2, smdiv 0.1, emdiv 0.01')
FILL_RUNS = os.environ.get('FILL_RUNS', '').split(',') if os.environ.get('FILL_RUNS') else None
SPECIES = ('qv', 'qc', 'qr', 'qi', 'qs', 'qg')
# (run, call[, species]): calls are RK stages, 3 per step
ADV = [('qss_moist_adv0', 1), ('qss_moist_adv0', 3), ('qss_moist_adv0', 17), ('qss_moist_adv0', 30),
       ('qss_moist', 2), ('qss_moist', 29), ('qss_rot_moist', 2), ('qss_rot_moist', 29)] + \
    [('qss_mp6_long', 178, sp) for sp in SPECIES[1:]] + [('qss_mp6_long', 450, sp) for sp in ('qv', 'qr', 'qg')]
CQ = [('qss_moist', 1), ('qss_moist', 17), ('qss_moist', 30), ('qss_mp6_long', 178), ('qss_mp6_long', 450)]
TOL = ('Each Linf assertion is the error over the whole field, bounded by %g times the largest |WRF value| of that '
       'field (the rel 1e-9 convention for double-precision references, applied to the field).' % REL)


def load(run, name, call):
    v = json.load(open(f'{DATA}/runs/{run}/dumps/esm_dump_{name}_{call}.json'))['vars']

    def A(k):
        x = v[k]
        a = np.array(x['data'], dtype=float)
        return a.reshape(x['shape'], order='F') if x['shape'] else a.ravel()[0]
    A.keys = set(v)
    return A


def stage(call):
    step, k = divmod(call - 1, 3)
    return f'RK stage {k + 1} of step {step + 1}'


def imports(names):
    return [{'ref': '${ESD_ROOT}/grids/wrf_arw_c/' + r + '.esm',
             'bindings': {'NX': NXYL[0], 'NY': NXYL[1], 'NLEV': NXYL[2]}} for r in names]


def advection(run, call, sp='qv'):
    M = load(run, 'moist_upd', call)
    assert int(M('rk_step')) == call - 3 * ((call - 1) // 3)
    if run in ('qss_moist', 'qss_rot_moist'):
        assert int(M('rk_step')) < 3, 'advect_scalar_pd is not this component'
    m = 'WRFScalarAdvection'
    ov = {f'{m}.q': jl(M(f'q_star_{sp}')), f'{m}.ru': jl(M('ru_m')), f'{m}.rv': jl(M('rv_m')), f'{m}.ww': jl(M('ww_m'))}
    ov.update({f'{m}.{k}': jl(M(k)) for k in ['rdnw', 'fnm', 'fnp', 'msftx']})
    ov.update({f'{m}.{k}': float(M(k)) for k in ['rdx', 'rdy']})
    ov.update({f'{m}.{k}': 1.0 for k in ('open_xs', 'open_xe', 'open_ys', 'open_ye')})
    asserts = [check(m, 'adv_q', 'x,y,l', M(f'advect_tend_{sp}'), 0.0)]
    what = (f'rk_scalar_tend\'s advect_scalar on {sp}: its inputs the predictor {sp} (moist) and the stage-averaged mass '
            'fluxes ru_m, rv_m, ww_m, its output advect_tend')
    return ov, asserts, what, ['rules/wrf_adv5_x_open', 'rules/wrf_adv5_y_open', 'rules/wrf_adv3_lev']


# interior interfaces checked point by point: cqw is set by calc_cq on k = 2..NLEV only
POINTS = [(1, 1, 2), (4, 5, 2), (10, 9, 3), (7, 2, 5), (3, 8, 8), (10, 1, 8)]


def coefficients(run, call):
    M = load(run, 'moist_upd', call)
    P = load(run, 'ss_prep', call)
    m = 'WRFMoistureCoefficients'
    qt = sum(M(f'q_star_{sp}') for sp in SPECIES if f'q_star_{sp}' in M.keys)
    ov = {f'{m}.q_tot': jl(qt)}
    ov.update({f'{m}.{k}': float(P(k)) for k in ['cf1', 'cf2', 'cf3']})
    asserts = [check(m, 'cqu', 'xs,y,l', P('cqu'), 0.0), check(m, 'cqv', 'x,ys,l', P('cqv'), 0.0)]
    cq1 = P('cqw')  # (i, k, j), k on the interfaces
    for i, j, k in POINTS:
        e = float(cq1[i - 1, k - 1, j - 1])
        asserts.append({'variable': f'{m}.cq1[{i},{j},{k}]', 'time': 0.0, 'expected': e,
                        'tolerance': {'abs': 0.0, 'rel': REL}})
    what = ('calc_cq on the predictor total moisture (moist at the stage\'s start: the sum of the moist_upd dump\'s q_star_* over the '
            'species the run carries); expected '
            'ss_prep\'s cqu and cqv over the whole field and its cqw (= cq1 after pg_buoy_w) at six interior '
            'interfaces, points (i, j, k) %s' % ', '.join(str(p) for p in POINTS))
    return ov, asserts, what, ['stencils/wrf_avg_x_open', 'stencils/wrf_avg_y_open', 'stencils/wrf_mid_lev_mass']


MPI = [('qss_mp6', 1), ('qss_mp6', 10), ('qss_mp6_long', 60), ('qss_mp6_long', 150)]


def mp_interface(run, call):
    """The microphysics step of big step `call` (one 'mp3d' dump per step): moist_physics_prep_em's outputs from the
    dynamics state, and moist_physics_finish_em's theta_m update from the microphysics_driver's theta and moist out."""
    D0, D1 = load(run, 'mp3d', call), load(run, 'mp3d_out', call)

    def D(k):
        return D1(k) if k in D1.keys else D0(k)
    D.keys = D0.keys | D1.keys
    m = 'WRFMicrophysicsInterface'
    dt = float(D('dt'))
    ov = {f'{m}.{k}': jl(D(d)) for k, d in [('t_m', 't_2'), ('q_v', 'qv'), ('p', 'p'), ('pb', 'pb'), ('al', 'al'),
                                             ('alb', 'alb'), ('ph', 'ph_2'), ('phb', 'phb'), ('mut', 'muts'),
                                             ('c1h', 'c1h'), ('c2h', 'c2h')]}
    ov[f'{m}.dt'] = dt
    ov[f'{m}.mp_tend_lim'] = float(D('mp_tend_lim'))
    ov[f'{m}.dth_dt'] = jl((D('th_phy_out') - D('th_phy')) / dt)
    for sp in SPECIES:
        if sp in D.keys:
            ov[f'{m}.d{sp}_dt'] = jl((D(f'{sp}_out') - D(sp)) / dt)
    lay = D('c1h')[None, :, None] * D('muts')[:, None, :] + D('c2h')[None, :, None]
    asserts = [check(m, 'th_phy', 'x,y,l', D('th_phy'), 0.0), check(m, 'pi_phy', 'x,y,l', D('pi_phy'), 0.0),
               check(m, 'p_phy', 'x,y,l', D('p_phy'), 0.0), check(m, 'rho', 'x,y,l', D('rho'), 0.0),
               check(m, 'z_at_w', 'x,y,ln', D('z_at_w'), 0.0), check(m, 'dz8w', 'x,y,l', D('dz8w'), 0.0),
               check(m, 'z', 'x,y,l', D('z'), 0.0),
               check(m, 'h_diabatic', 'x,y,l', D('h_diabatic'), 0.0),
               # t_2_out - t_2 is a difference of two ~300 K values: below 16 ulp of mass*theta_m/dt it is round-off
               # (steps with no microphysics, where WRF's expected value is that round-off and nothing else)
               check(m, 'dTh_mp', 'x,y,l', lay * (D('t_2_out') - D('t_2')) / dt,
                     16 * np.finfo(float).eps * float(np.abs(lay * (D('t_2') + float(D('t0')))).max()) / dt / REL)]
    what = ('the \'mp3d\' and \'mp3d_out\' dumps of the microphysics step: inputs the state after the RK loop (t_2, qv, p, pb, al, alb, ph_2, '
            'phb, muts) and the scheme\'s rates over the call, (theta and moist out of microphysics_driver minus in)/dt; '
            'expected moist_physics_prep_em\'s th_phy, pi_phy, p_phy, rho, z_at_w, dz8w and z, moist_physics_finish_em\'s '
            'h_diabatic, and the coupled theta_m tendency (c1h muts + c2h)(t_2 after finish - t_2 before)/dt, whose bound '
            'has a floor of 16 ulp of (c1h muts + c2h)(t_2 + t0)/dt, the round-off of that difference')
    return ov, asserts, what, []


def mp_stage(call):
    return f'the microphysics step of big step {call}'


COMPONENTS = {
    'scalar_advection.esm': ('WRFScalarAdvection', advection, 'adv', ADV),
    'moisture_coefficients.esm': ('WRFMoistureCoefficients', coefficients, 'cq', CQ),
    'microphysics_interface.esm': ('WRFMicrophysicsInterface', mp_interface, 'mpi', MPI),
}


def main():
    for fname, (model, fn, prefix, cases) in COMPONENTS.items():
        path = os.path.join(COMP, fname)
        doc = json.load(open(path))
        tests = {t['id']: t for t in doc['models'][model].get('tests', [])}
        for case in cases:
            run, call = case[:2]
            if FILL_RUNS and run not in FILL_RUNS:
                continue
            ov, asserts, what, rules = fn(*case)
            tid = f'{prefix}_{run}_call{call}' + (f'_{case[2]}' if len(case) > 2 else '')
            tests[tid] = {
                'id': tid,
                'description': (f'Reference: {build(run)}, {RUNS[run]}; dump call {call} = {(mp_stage if fn is mp_interface else stage)(call)}; {what}. '
                                + ('' if fn is mp_interface else 'Lateral rules injected: grids/wrf_arw_c open along x and y. ')
                                + ('The map factors are non-uniform (0.95 to 1.05, conformal), the size of the 36 km CONUS Lambert grid\'s, so every '
                                   'map-factor term is exercised. ' if 'rot' in run else 'Every map factor is 1. ')
                                + f'{TOL} Filled by tools/fill_wrf_moist_tests.py.'),
                'time_span': {'start': 0.0, 'end': 0.0},
                **({'operator_imports': imports(rules)} if rules else {}),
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


WSM6_DOC = os.path.join(HERE, '..', 'couplings', 'eqweather_wsm6_ideal_split_open.esm')
WSM6_STAGES = (178, 179, 180)  # the RK stages of big step 60 of qss_mp6_long (12 minutes in, every hydrometeor present)


def main_split_wsm6():
    """The WSM6 split document's tests: as main_split, on the mp_physics 6 run, with every moist species as a coupled
    state and WRF's h_diabatic feedback (the previous step's microphysics heating, which rk_addtend_dry adds to t_tend as
    (c1h mut + c2h) h_diabatic / m_y in every stage) taken out of WRF's tendency, since this document does not carry the
    microphysics yet."""
    import fill_wrf_acoustic_tests as fa
    run = 'qss_mp6_long'
    fa.SPLIT_CASES['qss_mp6_ray'] = (run, 1.0, BUILD_MP6.split('), ', 1)[1] + ', mp_physics 6, moist_adv_opt 0')
    doc = json.load(open(WSM6_DOC))
    m = doc['models']['SplitTests']
    tests = {t['id']: t for t in m.get('tests', [])}
    for call in WSM6_STAGES:
        P = load(run, 'ss_prep', call)
        M = load(run, 'moist_upd', call)
        step = (call - 1) // 3 + 1
        hd = load(run, 'mp3d_out', step - 1)('h_diabatic')
        lay = P('c1h')[None, :, None] * P('mut')[:, None, :] + P('c2h')[None, :, None]
        t = fa.split_test('qss_mp6_ray', call, moist=True, t_forcing=lay * hd / P('msfty')[:, None, :])
        for sp in SPECIES[1:]:
            t['initial_conditions'][f'EqWeatherMoistScalars.Q_{sp}'] = jl(lay * M(f'q_star_{sp}'))
        P1, M1 = load(run, 'ss_prep', 1), load(run, 'moist_upd', 1)
        t0, rvovrd = 300.0, 461.6 / 287.0
        t_dry = (P1('t_1')[0, :, 0] + t0) / (1.0 + rvovrd * M1('q_star_qv')[0, :, 0]) - t0
        t['parameter_overrides']['EqWeatherDryIdealSplit.t_base'] = t_dry.tolist()
        t['assertions'] += [check('Mc', 'cqu', 'xs,y,l', P('cqu'), 0.0), check('Mc', 'cqv', 'x,ys,l', P('cqv'), 0.0)]
        t['description'] = (t['description'].replace('code/.build-cache/wrf-r8-tendf, ctessum-claude/WRF earthsciml-instrumented 380e4cf8',
                                                     BUILD_MP6.split('(', 1)[1].split('), ', 1)[0])
                            .replace('tools/fill_wrf_acoustic_tests.py.', 'tools/fill_wrf_moist_tests.py.')
                            + ' Moist: every WSM6 species is a coupled state, (c1h mut + c2h) times the moist_upd dump\'s '
                              'predictor q_star_*; the moisture coefficients (from the total moisture) Mc.cqu, Mc.cqv are also '
                              'asserted against ss_prep\'s. WRF\'s t_tend also holds the previous step\'s microphysics heating '
                              'h_diabatic (the mp3d dump of the step before), (c1h mut + c2h) h_diabatic / m_y, which this '
                              'document does not carry yet; it is taken out of the expected t_tend. t_base is WRF\'s, the DRY '
                              'theta perturbation of the initial sounding (FORTRAN_BUGS B40).')
        tests[t['id']] = t
    m['tests'] = list(tests.values())
    json.dump(doc, open(WSM6_DOC, 'w'), indent=1)
    open(WSM6_DOC, 'a').write('\n')
    print('wsm6 split', len(tests), 'tests')


if __name__ == '__main__':
    {'split': main_split, 'split_wsm6': main_split_wsm6}.get(' '.join(sys.argv[2:]), main)()
