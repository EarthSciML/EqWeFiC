#!/usr/bin/env python3
"""Fill the tests of the 3-D column-physics pieces (physics_interface.esm and couplings/eqweather_3d_physics_split_open.esm)
from r8 WRF dumps.

usage: fill_wrf_physics_tests.py [<data-dir>] [iface|split|slab|rad]

'slab' fills couplings/eqweather_3d_physics_slab_open.esm from runs/qss_slab (the same case with the slab land surface,
sf_surface_physics 1, num_soil_layers 5, and its full-domain 'slab' dumps).
'rad' fills couplings/eqweather_3d_physics_rad_open.esm from runs/qss_rad (qss_slab with RRTM and Dudhia, radt 0.4 min).

<data-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_small_step. Its runs/qss_pbl/dumps hold
the 'phys3d_in', 'phys3d_sfc' and 'phys3d_out' dumps of the ctessum-claude/WRF fork (branch earthsciml-instrumented,
code/.build-cache/wrf-r8-phys; data/eqwefic/notes/arw_physics_3d.md), one per big step: phy_prep's outputs and the
surface fields on entry to the physics (first_rk_step_part1), the surface layer's and YSU's outputs after the PBL
driver, and after calculate_phy_tend / update_phy_ten / conv_t_tendf_to_moist the coupled tendencies (first_rk_step_part2).

This only extracts numbers; the equations are hand-written and never touched. Tests are replaced by id.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MODE = sys.argv.pop() if len(sys.argv) > 1 and sys.argv[-1] in ('iface', 'split', 'slab', 'rad') else None
# the helper modules read the data directory from sys.argv[1] when they are imported
import fill_wrf_acoustic_tests as fa  # noqa: E402
from fill_wrf_arw_3d_tests import REL, SH, check, jl  # noqa: E402
from fill_wrf_moist_tests import load  # noqa: E402
from esm_compact_json import dumps  # noqa: E402

RUN = 'qss_pbl'
BUILD = ('WRF 4.8 r8 build (gfortran -fdefault-real-8; code/.build-cache/wrf-r8-phys, ctessum-claude/WRF '
         'earthsciml-instrumented 9b7dab43, the mp6 build plus the phys3d_in/phys3d_sfc/phys3d_out dumps), em_quarter_ss moist '
         '(the qss input_sounding with its qv; ideal.exe sets xland = 1, mavail 0.3, znt 0.1 everywhere, so this is a '
         'land surface with a fixed skin temperature: sf_surface_physics 0), sf_sfclay_physics 1 (sfclayrev), '
         'bl_pbl_physics 1 (YSU, ysu_topdown_pblmix 1), isfflx 1, mp_physics 0, ra 0, open x and y, NX 10, NY 9, '
         'NLEV 8, dx 2 km, dt 12 s, time_step_sound 6, diff_opt 0, damp_opt 2, smdiv 0.1, emdiv 0.01, moist_adv_opt 0')
COMP = os.path.join(HERE, '..', 'components', 'atmospheric_dynamics', 'wrf_arw_3d', 'physics_interface.esm')
DOC = os.path.join(HERE, '..', 'couplings', 'eqweather_3d_physics_split_open.esm')
STEPS = (1, 5, 10)
LAGGED = ('ust', 'ustm', 'mol', 'qsfc', 'hfx', 'qfx', 'znt', 'pblh')
TOLDESC = ('Each Linf assertion is the error over the whole field, bounded by %g times the largest |WRF value| of that '
           'field unless the assertion says otherwise.' % REL)


def phys(step, run=RUN):
    I, S, O = (load(run, n, step) for n in ('phys3d_in', 'phys3d_sfc', 'phys3d_out'))
    return I, S, O


def iface_test(step):
    I, S, O = phys(step)
    P = load(RUN, 'ss_prep', 3 * (step - 1) + 1)  # the stage-1 predictor = the time-n state the physics read
    m = 'WRFPhysicsInterface'
    ov = {f'{m}.{k}': jl(v) for k, v in [
        ('t_m', O('t_1')), ('q_v', O('qv_old')), ('u', P('u_save')), ('v', P('v_save')), ('mut', O('mut')),
        ('c1h', O('c1h')), ('c2h', O('c2h')), ('msfuy', P('msfuy')), ('msfvx', P('msfvx')),
        # the theta conv_t_tendf_to_moist reads: (t_1 + t0)/(1 + a qv_old), with WRF's t_1 one step old (FORTRAN_BUGS B42)
        ('th_phy', (O('t_1') + 300.0) / (1.0 + float(O('rvovrd')) * O('qv_old'))),
        ('t_phy', I('t')), ('p_hyd', I('p_hyd')), ('dz8w', I('dz8w')), ('p_hyd_w', I('p_hyd_w')),
        ('dth_dt', S('rthblten')), ('du_dt', S('rublten')), ('dv_dt', S('rvblten')), ('dqv_dt', S('rqvblten'))]}
    ov[f'{m}.znw'] = np.concatenate([[1.0], 1.0 + np.cumsum(P('dnw'))]).tolist()
    asserts = [check(m, 'u_phy', 'x,y,l', I('u'), 0.0), check(m, 'v_phy', 'x,y,l', I('v'), 0.0),
               check(m, 'psfc', 'x,y', I('p_hyd_w')[:, 0, :], 0.0),
               check(m, 'rublten', 'x,y,l', O('rublten'), 0.0), check(m, 'rvblten', 'x,y,l', O('rvblten'), 0.0),
               check(m, 'ru_tendf', 'xs,y,l', O('ru_tendf'), 0.0), check(m, 'rv_tendf', 'x,ys,l', O('rv_tendf'), 0.0),
               check(m, 't_tendf', 'x,y,l', O('t_tendf'), 0.0), check(m, 'dQqv_phys', 'x,y,l', O('qv_tend'), 0.0)]
    return {'id': f'iface_{RUN}_step{step}',
            'description': (f'Reference: {BUILD}; big step {step}. Inputs: the time-n state the physics read (t_1, '
                            'qv_old, mut, c1h, c2h of the phys3d_out dump; u_save, v_save and the map factors of the '
                            'stage-1 ss_prep dump), the dry theta conv_t_tendf_to_moist reads, (t_1 + t0)/(1 + (R_v/R_d) qv_old), which at every step after the first is the PREVIOUS step\'s theta_m because WRF updates t_1 only later in the step (FORTRAN_BUGS B42; at step 1 it equals phy_prep\'s th_phy), phy_prep\'s t_phy, dz8w and the hydrostatic p_hyd and p_hyd_w that first_rk_step_part1 passes the surface and PBL drivers as P_PHY and P8W (phys3d_in), and YSU\'s '
                            'uncoupled tendencies after the PBL driver (phys3d_sfc). Expected: phy_prep\'s u_phy, v_phy and '
                            'PSFC = p_hyd_w(1) (the P8W first_rk_step_part1 passes the surface driver), calculate_phy_tend\'s coupled RUBLTEN/RVBLTEN, and after update_phy_ten and '
                            'conv_t_tendf_to_moist ru_tendf, rv_tendf, t_tendf and moist_tend(qv) (phys3d_out). Lateral '
                            'stencils: grids/wrf_arw_c wrf_avg_x/wrf_avg_y on open boundaries. Every map factor is 1. '
                            f'{TOLDESC} Filled by tools/fill_wrf_physics_tests.py.'),
            'time_span': {'start': 0.0, 'end': 0.0},
            'operator_imports': [{'ref': '${ESD_ROOT}/grids/wrf_arw_c/stencils/' + s + '.esm',
                                  'bindings': {'NX': 10, 'NY': 9, 'NLEV': 8}}
                                 for s in ('wrf_avg_x_open', 'wrf_avg_x_u', 'wrf_avg_y_open', 'wrf_avg_y_v')],
            'parameter_overrides': ov, 'assertions': asserts}


def main_iface():
    doc = json.load(open(COMP))
    m = doc['models']['WRFPhysicsInterface']
    tests = {t['id']: t for t in m.get('tests', [])}
    for s in STEPS:
        t = iface_test(s)
        tests[t['id']] = t
    m['tests'] = list(tests.values())
    open(COMP, 'w').write(dumps(doc) + '\n')
    print('physics_interface', len(tests), 'tests')


PBLT = ('rthblten', 'rublten', 'rvblten', 'rqvblten')
YSI = (('th', 'th', 'rthblten'), ('u', 'u', 'rublten'), ('v', 'v', 'rvblten'), ('qv', 'qv', 'rqvblten'),
       ('qc', None, 'rqcblten'), ('qi', None, 'rqiblten'))  # Ysi state, phys3d_in field (none: mp_physics 0), tendency
LIMIT_RUNS = ('qss_pbl_dt01', 'qss_pbl_dt005')  # the same case at dt = 0.1 s and 0.05 s, one step each


def limit_ref(I, O):
    """YSU's step-1 tendencies in the limit dt -> 0: Richardson extrapolation 2 T(0.05 s) - T(0.1 s) of the uncoupled
    tendencies of the two short-step runs (step 1 starts from the same initial state whatever dt is). YSU solves its
    diffusion implicitly over the step, so WRF's 12 s tendency differs from the instantaneous derivative the component
    evaluates by O(dt K/dz^2) (1.4e-4 of the field for u here); the extrapolation leaves O(dt^2). The interface's coupled
    tendencies follow from them through WRF's own formulas (calculate_phy_tend, update_phy_ten's zero-gradient face average,
    conv_t_tendf_to_moist with the time-n theta, which at step 1 is t_1), which the physics_interface tests check against
    WRF at 1e-9."""
    A, B = (load(r, 'phys3d_sfc', 1) for r in LIMIT_RUNS)
    pbl = {k: 2.0 * B(k) - A(k) for k in PBLT}
    mass = O('c1h')[None, :, None] * O('mut')[:, None, :] + O('c2h')[None, :, None]
    face = lambda r, ax: np.concatenate([r.take([0], ax), 0.5 * (r.take(range(1, r.shape[ax]), ax) +
                                                              r.take(range(r.shape[ax] - 1), ax)), r.take([-1], ax)], ax)
    a, qv = float(O('rvovrd')), O('qv_old')
    th = (O('t_1') + 300.0) / (1.0 + a * qv)
    return pbl, {'u': face(mass * pbl['rublten'], 0), 'v': face(mass * pbl['rvblten'], 2),
                 't': mass * ((1.0 + a * qv) * pbl['rthblten'] + a * th * pbl['rqvblten']), 'q': mass * pbl['rqvblten']}


def split_phys_test(step, tol, run=RUN, limit=None, build=BUILD):
    """The stage-1 split test of big step `step` (fill_wrf_acoustic_tests.split_test on this run) with the physics
    mounted: its frozen tendencies are taken out of WRF's sums like the Rayleigh terms, and asserted, with the surface
    layer's, YSU's and phy_prep's outputs, against the dumps of the same step."""
    limit = step == 1 if limit is None else limit
    case = f'{run}_ray'
    fa.SPLIT_CASES[case] = (run, 1.0, build.split('), ', 1)[1])
    stage = 3 * (step - 1) + 1
    I, S, O = phys(step, run)
    P = load(run, 'ss_prep', stage)
    msfuy, msfvx, msfty = P('msfuy'), P('msfvx'), P('msfty')
    dU, dV, dT = O('ru_tendf') / msfuy[:, None, :], O('rv_tendf') / msfvx[:, None, :], O('t_tendf')
    # WRF's own (dt = 12 s) physics tendencies leave WRF's sums. The interface reads YSU's implicit step (Ysi, set
    # below to WRF's own step), so it is asserted against WRF's 12 s values; YSU's instantaneous tendencies against
    # limit_ref at step 1
    pbl, phys_ref = {k: S(k) for k in PBLT}, {'u': dU, 'v': dV, 't': dT, 'q': O('qv_tend')}
    if limit:
        pbl = limit_ref(I, O)[0]
    t = fa.split_test(case, stage, moist=True, t_forcing=dT / msfty[:, None, :])
    for a in t['assertions']:  # take the physics out of WRF's ru_tend and rv_tend as split_test did t_tend
        if a['variable'].endswith('.ru_tend_dyn') or a['variable'].endswith('.rv_tend_dyn'):
            sh, d = ('xs,y,l', dU) if a['variable'].endswith('ru_tend_dyn') else ('x,ys,l', dV)
            ref = np.transpose(np.array(a['reference']['expr']['args'][0]['value']), (0, 2, 1)) - d
            a.update(check(a['variable'].split('.')[0], a['variable'].split('.')[1], sh, ref, 0.0))
    P1, M1 = load(run, 'ss_prep', 1), load(run, 'moist_upd', 1)
    t0, rvovrd = 300.0, 461.6 / 287.0
    t['parameter_overrides']['EqWeatherDryIdealSplit.t_base'] = \
        ((P1('t_1')[0, :, 0] + t0) / (1.0 + rvovrd * M1('q_star_qv')[0, :, 0]) - t0).tolist()
    ov, ic = t['parameter_overrides'], t['initial_conditions']
    for k in LAGGED:  # both sets: the run config's first lag_advance copies _next into _prev
        ic[f'Lag.{k}_prev'] = ic[f'Lag.{k}_next'] = jl(I(k))
    for k in ('tsk', 'xland', 'mavail'):  # fields over (x, y): through the Lag library, not the lifted per-column defaults
        ov[f'Lag.{k}'] = jl(I(k))
    ov['Sfc.dx'] = float(I('dx'))
    ov['Sfc.isfflx'] = float(I('isfflx'))
    for k in ('lakemask', 'water_depth', 'shalwater_z0', 'scm_force_flux', 'isftcflx', 'iz0tlnd'):
        ov[f'Sfc.{k}'] = 0.0
    ov['Pbl.topdown'] = float(I('ysu_topdown_pblmix'))
    # YSU's implicit step as WRF took it: x_n + 2 dt R (bl_ysu.F90 solves over dt2 = 2 dt and returns (x_{n+1} - x_n)/dt2)
    dt2 = 2.0 * float(I('dt'))
    for f, w, ten in YSI:
        ic[f'Ysi.{f}_s'] = jl((I(w) if w else 0.0) + dt2 * S(ten))
    ov['Prep.p_top'] = float(I('p_hyd_w')[0, -1, 0])

    def c(m, v, sh, ref, key):
        a = check(m, v, sh, ref, 0.0)
        if key in tol:
            a['tolerance'] = {'abs': tol[key] * float(np.abs(ref).max()), 'rel': 0.0}
        return a
    t['assertions'] += [
        c('Phys', 'dU_phys', 'xs,y,l', phys_ref['u'], 'u'), c('Phys', 'dV_phys', 'x,ys,l', phys_ref['v'], 'v'),
        c('Phys', 'dTh_phys', 'x,y,l', phys_ref['t'], 't'), c('Phys', 'dQqv_phys', 'x,y,l', phys_ref['q'], 'q'),
        c('Prep', 'theta', 'x,y,l', I('th'), 'prep'), c('Prep', 'T', 'x,y,l', I('t'), 'prep'),
        c('Prep', 'p', 'x,y,l', I('p'), 'prep'), c('Prep', 'rho', 'x,y,l', I('rho'), 'prep'),
        c('Prep', 'dz8w', 'x,y,l', I('dz8w'), 'prep'), c('Prep', 'p8w', 'x,y,ln', I('p8w'), 'prep'),
        c('Prep', 'p_hyd_w', 'x,y,ln', I('p_hyd_w'), 'prep'), c('Phys', 'u_phy', 'x,y,l', I('u'), 'prep'),
        c('Phys', 'v_phy', 'x,y,l', I('v'), 'prep')] + [
        c('Sfc', k, 'x,y', S(k), 'sfc') for k in ('ust', 'ustm', 'mol', 'qsfc', 'hfx', 'qfx', 'br', 'wspd', 'u10',
                                                   'v10', 'znt', 'regime')] + [
        c('Pbl', 'hpbl', 'x,y', S('pblh'), 'pbl'),
        c('Pbl', 'dthdt', 'x,y,l', pbl['rthblten'], 'pblt'), c('Pbl', 'dudt', 'x,y,l', pbl['rublten'], 'pblt'),
        c('Pbl', 'dvdt', 'x,y,l', pbl['rvblten'], 'pblt'), c('Pbl', 'dqvdt', 'x,y,l', pbl['rqvblten'], 'pblt')] + [
        # the implicit step's residual: YSU's diffusion at WRF's x_{n+1} with the time-n coefficients is WRF's tendency
        c('Ysi', f'{f}_rate', 'x,y,l', S(ten), 'ysi') for f, w, ten in YSI[:4]]
    t['id'] = f'phys_{run}_step{step}_stage1'
    t['description'] = (t['description'].replace('code/.build-cache/wrf-r8-tendf, ctessum-claude/WRF earthsciml-instrumented 380e4cf8',
                                                 'code/.build-cache/wrf-r8-phys, ctessum-claude/WRF earthsciml-instrumented 9b7dab43')
                        .replace('tools/fill_wrf_acoustic_tests.py.', 'tools/fill_wrf_physics_tests.py.')
                        + ' Moist: the coupled qv state is (c1h mut + c2h) times the moist_upd dump\'s predictor q_star_qv; '
                          't_base is WRF\'s, the DRY theta perturbation of the initial sounding (FORTRAN_BUGS B40). PHYSICS: '
                          'WRF\'s tendencies also hold the column physics\' frozen ru_tendf/msfuy, rv_tendf/msfvx and '
                          't_tendf/msfty (phys3d_out of this step), taken out of the expected sums and asserted against the '
                          'interface\'s dU_phys, dV_phys, dTh_phys; with phy_prep\'s fields (phys3d_in), the surface layer\'s and '
                          'YSU\'s outputs (phys3d_sfc). The surface layer\'s previous-step inputs are the Lag states, set from '
                          'phys3d_in (WRF\'s fields on entry to the step\'s physics); skin temperature, land mask and moisture '
                          'availability are WRF\'s. ' + (LIMITNOTE if limit else STEPNOTE))
    return t


LIMITNOTE = ('At this first step YSU\'s tendencies, and the interface\'s that follow from them, are asserted against WRF in the '
             'limit dt -> 0 (Richardson extrapolation of one-step runs at dt = 0.1 s and 0.05 s, runs/qss_pbl_dt01 and '
             'qss_pbl_dt005, which start from the same state): YSU solves its diffusion implicitly over the 12 s step, '
             'so WRF\'s own tendency is not the derivative the component evaluates (it differs by up to 1.4e-4 of the '
             'field for u, 9e-6 for theta). Bound 1e-6 of the field: the extrapolation leaves O(dt^2), and the largest '
             'difference measured is 1.2e-7 of the field (dthdt; u, v and qv 4e-9).')
LIMITTOL = {'ysi': 1e-9, 'pblt': 1e-6, 'u': 1e-9, 'v': 1e-9, 't': 1e-9, 'q': 1e-9}
STEPNOTE = ('At this later step there is no dt -> 0 reference for the state WRF reached, so YSU\'s tendencies and the '
            'interface\'s that follow from them are asserted against WRF\'s 12 s values at 5e-4 of the field: the implicit-'
            'step difference measured at step 1 is up to 1.4e-4 (u), and dTh_phys also carries FORTRAN_BUGS B42 (WRF\'s '
            'conv_t_tendf_to_moist reads the previous step\'s theta_m; 7e-5 of the field here).')
STEPTOL = {'ysi': 1e-9, 'pblt': 5e-4, 'u': 1e-9, 'v': 1e-9, 't': 5e-4, 'q': 1e-9}


def main_split():
    doc = json.load(open(DOC))
    m = doc['models'].setdefault('SplitTests', {'variables': {}, 'equations': [], 'tests': []})
    tests = {t['id']: t for t in m.get('tests', [])}
    for s in STEPS:
        t = split_phys_test(s, LIMITTOL if s == 1 else STEPTOL)
        tests[t['id']] = t
    m['tests'] = list(tests.values())
    open(DOC, 'w').write(dumps(doc) + '\n')
    print('3-D physics split', len(tests), 'tests')


SLAB_RUN = 'qss_slab'
SLAB_DOC = os.path.join(HERE, '..', 'couplings', 'eqweather_3d_physics_slab_open.esm')
BUILD_SLAB = ('WRF 4.8 r8 build (gfortran -fdefault-real-8; code/.build-cache/wrf-r8-phys, ctessum-claude/WRF '
              'earthsciml-instrumented a4202b3d: the phys3d_in/phys3d_sfc/phys3d_out dumps, and the slab soil initialized '
              'by process_soil_ideal, which stock em_quarter_ss never calls), em_quarter_ss moist (xland = 1, mavail 0.3, '
              'znt 0.1 everywhere), sf_surface_physics 1 (the 5-layer slab: DZS = 1, 2, 4, 8, 16 cm, TSLB linear from TSK '
              'to TMN = TSK - 0.5 K, thc 0.04, emiss 0.85, ifsnow 1, no snow; with ra 0 WRF passes the slab radiation = '
              'false, so it emits nothing and gsw = glw = 0), sf_sfclay_physics 1 (sfclayrev), bl_pbl_physics 1 (YSU, '
              'ysu_topdown_pblmix 1), isfflx 1, mp_physics 0, ra 0, open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, '
              'time_step_sound 6, diff_opt 0, damp_opt 2, smdiv 0.1, emdiv 0.01, moist_adv_opt 0')
SLABNOTE = ('THE SLAB. The land state is WRF\'s on entry to the step\'s physics (phys3d_in): Land.tsk = TSK, Land.T_s = '
            'TSLB(:, 1:4, :), and the fixed fields T_deep = TSLB(:, 5, :), tmn, thc, emiss, snowc, gsw, glw, ifsnow and '
            'radiation = 0 (the flag WRF passes with ra 0). Expected, after the surface driver (phys3d_sfc): the slab\'s '
            'HFX, QFX and QSFC, which overwrite the surface layer\'s and are what YSU reads (so the surface layer\'s own '
            'hfx, qfx and qsfc are not asserted: WRF does not keep them), CAPG, and the soil and skin rates '
            '(TSLB_new - TSLB)/dt and (TSK_new - TSK)/dt: at dt 12 s the slab takes NSOIL = 1 + IFIX(0.3) = 1 forward-Euler '
            'sub-step, so the increment over dt IS the rate the component evaluates at the step\'s state, up to the '
            'rounding of differencing 300 K values (5e-15 K/s). YSU sees the slab\'s fluxes; there is no dt -> 0 run '
            'of this case, so YSU\'s instantaneous tendencies are asserted against WRF\'s 12 s values at 5e-4 of the field '
            '(the implicit-step difference, 1.4e-4 for u in the no-land case), and the interface\'s tendencies, which '
            'read the implicit step, at 1e-9 (dTh_phys at 5e-4 after step 1 for FORTRAN_BUGS B42).')
SLABTOL = {1: dict(STEPTOL, t=1e-9), 5: STEPTOL, 10: STEPTOL}


def slab_test(step, run=SLAB_RUN, build=BUILD_SLAB, tol=SLABTOL):
    t = split_phys_test(step, tol[step], run=run, limit=False, build=build)
    I, S, O = phys(step, run)
    ov, ic = t['parameter_overrides'], t['initial_conditions']
    del ov['Lag.tsk']  # the slab document's skin temperature is the Land state
    SH['s'] = 'soil'  # WRF's soil arrays are (i, soil, j), which jl/check take like (i, k, j)
    ic['Land.tsk'] = jl(I('tsk'))
    ic['Land.T_s'] = jl(I('tslb')[:, :4, :])
    ov['Land.T_deep'] = jl(I('tslb')[:, 4, :])
    for k in ('tmn', 'thc', 'emiss', 'snowc', 'gsw', 'glw'):
        ov[f'Land.{k}'] = jl(I(k))
    ov['Land.ifsnow'] = jl(np.full(I('tsk').shape, float(I('ifsnow'))))
    ov['Land.radiation'] = jl(np.zeros(I('tsk').shape))
    t['assertions'] = [a for a in t['assertions'] if a['variable'] not in ('Sfc.hfx', 'Sfc.qfx', 'Sfc.qsfc')]
    dt = float(I('dt'))
    soil = (S('tslb') - I('tslb'))[:, :4, :] / dt
    t['assertions'] += [check('Lsm', k, 'x,y', S(k), 0.0) for k in ('hfx', 'qfx', 'qsfc', 'capg')] + [
        check('Lsm', 'dTs_dt', 'x,y,s', soil, 0.0), check('Lsm', 'dTsk_dt', 'x,y', (S('tsk') - I('tsk')) / dt, 0.0)]
    t['description'] += ' ' + SLABNOTE
    return t


def main_slab():
    doc = json.load(open(SLAB_DOC))
    m = doc['models']['SlabTests']
    tests = {t['id']: t for t in m.get('tests', [])}
    for s in STEPS:
        t = slab_test(s)
        tests[t['id']] = t
    m['tests'] = list(tests.values())
    open(SLAB_DOC, 'w').write(dumps(doc) + '\n')
    print('3-D physics slab', len(tests), 'tests')


RAD_RUN = 'qss_rad'
RAD_DOC = os.path.join(HERE, '..', 'couplings', 'eqweather_3d_physics_rad_open.esm')
BUILD_RAD = BUILD_SLAB.replace('a4202b3d', 'a4202b3d, RRTM_DATA -> RRTM_DATA_DBL').replace(
    'with ra 0 WRF passes the slab radiation = false, so it emits nothing and gsw = glw = 0), ',
    'radiation = true: it reads the held GSW and GLW and emits emiss sigma TSK^4), ').replace(
    'ra 0,', 'ra_lw_physics 1 (RRTM), ra_sw_physics 1 (Dudhia), radt 0.4 min (radiation at steps 1, 3, 5, 7, 9), '
    'start 12 UTC on day 1 (julian 0.5) at xlat = xlong = 0, albedo 0.2, co2vmr 379e-6, icloud 1,')
RADNOTE = ('RADIATION. The held radiation (Rad: the coupled RTHRATEN, GLW and GSW of the last call) is WRF\'s: RTHRATEN after '
           'calculate_phy_tend (phys3d_out), GLW and GSW on entry to the step\'s surface driver (phys3d_in), so the interface\'s '
           'dTh_phys and the slab\'s energy balance are checked with the radiation in them; the slab\'s radiation switch is on. '
           'The clock is set to the step: xtime0 = WRF\'s xtime and julian0 = WRF\'s julian at this step. %s')
RADCALL = ('This is a radiation step, so radiation_driver ran at its start and every radiation output is asserted against '
           'what it returned (phys3d_in, full domain, identical to the per-row rrtm/sw dumps): RRTM\'s heating (RTHRATENLW, '
           'Heat.dthdt), GLW and OLR, Dudhia\'s heating (RTHRATENSW, Sw.dthdt) and GSW, the solar geometry\'s cosine at '
           'xtime + radt/2 (COSZEN), the zero cloud fraction (mp_physics 0), and the capture observed Rad.rthraten_new, the '
           'coupled heating the run config\'s rad_capture map hands to the held state, against phys3d_out\'s RTHRATEN.')
RADHELD = ('This step calls no radiation: the held fields are those of step %d, and WRF\'s coupled RTHRATEN here equals that '
           'step\'s to %.0e of the field (while its uncoupled RTHRATEN has drifted by the column-mass ratio, %.1e; '
           'FORTRAN_BUGS N134).')
RADTOL = {1: SLABTOL[1], 5: SLABTOL[5], 10: dict(STEPTOL, ysi=1e-7, pblt=1e-3)}
RADTOLNOTE = ('At step 10 two bounds are wider than the slab document\'s, both measured: YSU\'s boundary-layer depth is '
              'ill-conditioned in this state (with every input YSU reads at round-off -- the slab\'s hfx to 1.3e-11 W/m2, the '
              'surface layer\'s ust to 4e-14 m/s -- hpbl differs from WRF\'s by 1.5e-6 m, against 7e-11 m in the slab case), '
              'which carries into the diffusivities, so the implicit step\'s residual (Ysi.*_rate) is bounded at 1e-7 of the '
              'field (3.3e-8 measured), and the implicit-step difference of YSU\'s u tendency is 5.4e-4 of the field, bounded '
              'at 1e-3.')
LW = 3e-5  # RRTM's longwave heating: the quantised transmittance lookup, see LWNOTE
LWNOTE = ('RRTM\'s heating, OLR and the coupled heating are bounded at 3e-5 of the field and everything else at 1e-9. RTRN sees '
          'the gas optical depth only through the quantised index ITR = INT(5000 TFF + 0.5), a jump of 1/5000 in the transition '
          'fraction, so a round-off difference in the column (the geometry here agrees with phy_prep\'s to 6e-14 K and 4e-11 Pa) '
          'can move one g-point of one layer to the neighbouring table entry. At step 5 that happens in two columns: OLR differs '
          'from WRF\'s by 9.1e-5 W/m2 at (7, 1) and 7.0e-7 W/m2 at (10, 6), and by 1.0-1.7e-7 W/m2 (4e-10) in the other 88 '
          '(measured column by column), and the heating by 2.5e-6 of its field (1.4e-5 of the coupled lw + sw sum, which '
          'partly cancel). At step 1 the heating agrees to 1.6e-8. GLW, Dudhia and the solar geometry agree to 1e-9.')


def rad_test(step):
    t = slab_test(step, run=RAD_RUN, build=BUILD_RAD, tol=RADTOL)
    I, S, O = phys(step, RAD_RUN)
    ov, ic = t['parameter_overrides'], t['initial_conditions']
    for k in ('gsw', 'glw'):  # the slab reads the held radiation, not the land state's fixed fields
        del ov[f'Land.{k}']
    shp = I('tsk').shape
    ov['Land.radiation'] = jl(np.ones(shp))
    ic['Rad.rthraten'] = jl(O('rthraten'))
    ic['Rad.glw'], ic['Rad.gsw'] = jl(I('glw')), jl(I('gsw'))
    ov['Rad.xtime0'], ov['Rad.julian0'] = float(I('xtime')), float(I('julian'))
    ov['Rad.radt'], ov['Rad.gmt'] = jl(np.full(shp, float(I('radt')))), jl(np.full(shp, float(I('gmt'))))
    for k in ('xlat', 'xlong', 'albedo'):
        ov[f'Rad.{k}'] = jl(I(k))
    stepra = int(round(float(I('stepra'))))
    if (step - 1) % stepra == 0:  # radiation_driver's call steps: 1, 1 + stepra, ...
        t['assertions'] += [
            check('Rad', 'rthraten_new', 'x,y,l', O('rthraten'), 0.0),
            check('Heat', 'dthdt', 'x,y,l', I('rthratenlw'), 0.0), check('Sw', 'dthdt', 'x,y,l', I('rthratensw'), 0.0),
            check('Heat', 'glw', 'x,y', I('glw'), 0.0), check('Heat', 'olr', 'x,y', I('olr'), 0.0),
            check('Sw', 'gsw', 'x,y', I('gsw'), 0.0), check('Sol', 'coszen', 'x,y', I('coszen'), 0.0),
            dict(check('Cldfra', 'cldfra', 'x,y,l', I('cldfra'), 0.0), tolerance={'abs': 0.0, 'rel': 0.0})]
        for a in t['assertions']:
            if a['variable'] in ('Rad.rthraten_new', 'Heat.dthdt', 'Heat.olr'):
                a['tolerance'] = {'abs': LW * a['tolerance']['abs'] / REL, 'rel': 0.0}
        note = RADCALL + ' ' + LWNOTE
    else:
        last = step - (step - 1) % stepra
        I0, _, O0 = phys(last, RAD_RUN)
        m = lambda O_: O_('c1h')[None, :, None] * O_('mut')[:, None, :] + O_('c2h')[None, :, None]
        dc = np.abs(O('rthraten') - O0('rthraten')).max() / np.abs(O0('rthraten')).max()
        du = np.abs(O('rthraten') / m(O) - O0('rthraten') / m(O0)).max() / np.abs(O0('rthraten') / m(O0)).max()
        note = RADHELD % (last, max(dc, 1e-16), du) + ' ' + RADTOLNOTE
    d = t['description']
    for a, b in (('earthsciml-instrumented 9b7dab43)', 'earthsciml-instrumented a4202b3d, RRTM_DATA -> RRTM_DATA_DBL)'),
                 ('snowc, gsw, glw, ifsnow and radiation = 0 (the flag WRF passes with ra 0)',
                  'snowc and ifsnow, with radiation = 1 (the flag WRF passes with a radiation scheme; the held GSW and GLW '
                  'are the radiation\'s, below)')):
        assert a in d, a
        d = d.replace(a, b)
    t['description'] = d + ' ' + RADNOTE % note
    return t


def main_rad():
    doc = json.load(open(RAD_DOC))
    m = doc['models']['RadTests']
    tests = {t['id']: t for t in m.get('tests', [])}
    for s in STEPS:
        t = rad_test(s)
        tests[t['id']] = t
    m['tests'] = list(tests.values())
    open(RAD_DOC, 'w').write(dumps(doc) + '\n')
    print('3-D physics radiation', len(tests), 'tests')


if __name__ == '__main__':
    {'iface': main_iface, 'split': main_split, 'slab': main_slab, 'rad': main_rad}.get(MODE, lambda: (main_iface(), main_split()))()
