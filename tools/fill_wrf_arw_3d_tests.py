#!/usr/bin/env python3
"""Fill the inline tests of the components/atmospheric_dynamics/wrf_arw_3d leaves from r8 WRF dumps.

usage: fill_wrf_arw_3d_tests.py [<data-dir>]

<data-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_arw_dyn. Its
runs/<case>/dumps hold the 'dyn3d', 'ww_cp' and 'p_rho_phi' dumps of the ctessum-claude/WRF fork
(branch earthsciml-instrumented; see data/eqwefic/notes/wrf_arw_dyn.md for the build and the runs).

This only extracts numbers: for each (component, case, call) it writes one test whose
parameter_overrides are the dumped inputs, whose operator_imports are the grids/wrf_arw_c rule
family matching the case's lateral boundaries, and whose assertions are Linf_error checks of each
reconstructed tendency against the dumped one, at abs = REL * max|WRF field| and rel = 0. The
equations of the components are hand-written; this script never touches them. Tests are replaced
by id, so a rerun after a recapture refreshes them in place.
"""
import json
import os
import sys

import numpy as np

DATA = sys.argv[1] if len(sys.argv) > 1 else '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_arw_dyn'
HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.join(HERE, '..', 'components', 'atmospheric_dynamics', 'wrf_arw_3d')
REL = 1e-9
NXYL = (10, 9, 8)  # NX, NY, NLEV of every reference run: the components' metaparameter defaults
CALLS = [2, 6]

# case: (x boundary, y boundary, description)
CASES = {
    'grav2d': ('periodic', 'periodic', 'em_grav2d_x (ideal_case 6: the dry 2-D gravity-wave case with a potential-temperature perturbation, flat, periodic x and y; the 2-D case run with NY 9 identical rows), NX 10, NY 9, NLEV 8, dx 100 m, dt 1 s'),
    'hill2d': ('open', 'periodic', 'em_hill2d_x (ideal_case 1: flow over a bell-shaped hill, terrain-following, open x, periodic y; the 2-D case run with NY 9 identical rows), NX 10, NY 9, NLEV 8, dx 2 km, dt 20 s'),
    'qss_open': ('open', 'open', 'em_quarter_ss dry (ideal_case 2, mp_physics 0: warm bubble in a sheared sounding, open x and y), NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s'),
    'qss_periodic': ('periodic', 'periodic', 'em_quarter_ss dry with periodic x and y, otherwise as qss_open'),
    'qss_rot_open': ('open', 'open', 'em_quarter_ss as qss_open, initialised by ideal.exe with ESM_IDEAL_ROT set (run_rot.sh): smooth periodic NON-UNIFORM map factors (0.95 to 1.05, conformal, each evaluated at its own staggered point), a varying Coriolis pair f, e (0.85e-4 to 1.37e-4 1/s) and a grid rotation sina, cosa (|alpha| up to 0.3 rad), so the Coriolis and map-factor curvature terms, identically 0 in the standard idealized cases, are taped'),
    'qss_rot_periodic': ('periodic', 'periodic', 'em_quarter_ss as qss_periodic, with the ESM_IDEAL_ROT map factors and rotating frame of qss_rot_open'),
    'hill3d_nd': ('open', 'open', 'em_quarter_ss made dry over an isolated 3-D bell-shaped hill (ideal.exe with ESM_IDEAL_HILL=500: ht = 500 m / (1 + r^2/(2 dx)^2)^1.5, centred at 0.4 NX, 0.55 NY, 10 to 500 m over the domain; ctessum-claude/WRF cf092a53, code/.build-cache/wrf-r8-terrain, run data/eqwefic/wrf_terrain/runs/hill3d_nd), hybrid_opt 2 (so c1h differs from 1 near the ground), open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, diff_opt 0, damp_opt 0'),
}
BUILD = {'hill3d_nd': 'code/.build-cache/wrf-r8-terrain, ctessum-claude/WRF cf092a53'}
ONLY = os.environ.get('FILL_CASES', '').split(',') if os.environ.get('FILL_CASES') else None
ROTATING = {'qss_rot_open', 'qss_rot_periodic'}
CALL_DESC = {1: 'RK stage 1 of step 1 (the initial state)', 2: 'RK stage 2 of step 1', 3: 'RK stage 3 of step 1',
             6: 'RK stage 3 of step 2'}

SH = {'x': 'x', 'xs': 'x_stag', 'y': 'y', 'ys': 'y_stag', 'l': 'lev', 'ln': 'lev_nodes'}


def rules(bx, by):
    r = 'rules/'
    s = 'stencils/'
    names = [r + f'wrf_adv5_x_{bx}', r + f'wrf_adv5_y_{by}', r + f'wrf_adv5_u_x_{bx}', r + f'wrf_adv5_u_y_{by}',
             r + f'wrf_adv5_v_x_{bx}', r + f'wrf_adv5_v_y_{by}', r + f'wrf_adv5_w_x_{bx}', r + f'wrf_adv5_w_y_{by}',
             r + 'wrf_adv3_lev', r + 'wrf_adv3_lev_u', r + 'wrf_adv3_lev_v', r + 'wrf_adv3_lev_w',
             r + f'wrf_diff_x_{bx}', r + f'wrf_diff_y_{by}', r + 'wrf_diff_lev', r + 'wrf_div_x', r + 'wrf_div_y',
             r + 'wrf_integral_lev_whole', r + 'wrf_integral_lev_nodes_cumulative_from_bottom',
             s + f'wrf_avg_x_{bx}', s + f'wrf_avg_x_v_{bx}', s + f'wrf_avg_x_w_{bx}', s + 'wrf_avg_x_u',
             s + f'wrf_avg_y_{by}', s + f'wrf_avg_y_u_{by}', s + f'wrf_avg_y_w_{by}', s + 'wrf_avg_y_v',
             s + 'wrf_interp_flux_lev_u', s + 'wrf_interp_flux_lev_v', s + 'wrf_avg_lev', s + 'wrf_interp_lev',
             r + f'wrf_vgrad6_x_{bx}', r + f'wrf_vgrad6_y_{by}', r + 'wrf_diff_lev_nodes', r + 'wrf_div_x_2d',
             r + 'wrf_div_y_2d', s + f'wrf_avg_x_2d_{bx}', s + f'wrf_avg_y_2d_{by}', s + 'wrf_mid_lev_u', s + 'wrf_mid_lev_v']
    return names


def load(case, name, call):
    path = f'{DATA}/runs/{case}/dumps/esm_dump_{name}_{call}.json'
    v = json.load(open(path))
    v = v.get('vars', v)

    def A(k):
        x = v[k]
        a = np.array(x['data'], dtype=float if x['kind'] != 'logical' else bool)
        return a.reshape(x['shape'], order='F') if x['shape'] else a.ravel()[0]
    return A


def jl(a):
    """Fortran (i, k, j) -> nested [i][j][k]; 2-D (i, j) and 1-D pass through."""
    a = np.asarray(a, dtype=float)
    return (np.transpose(a, (0, 2, 1)) if a.ndim == 3 else a).tolist()


def check(model, var, sh, ref, scale_floor):
    s = [SH[t] for t in sh.split(',')]
    idx = ['i', 'j', 'k'][:len(s)]
    scale = float(np.abs(ref).max())
    tol = REL * max(scale, scale_floor)
    return {'variable': f'{model}.{var}', 'time': 0.0, 'reduce': 'Linf_error', 'expected': 0.0,
            'tolerance': {'abs': tol, 'rel': 0.0},
            'reference': {'op': 'faq', 'output_idx': idx, 'args': [], 'ranges': {n: {'from': x} for n, x in zip(idx, s)},
                          'expr': {'op': 'index', 'args': [{'op': 'const', 'args': [], 'value': jl(ref)}, *idx]}}}


def flag(b):
    return 1.0 if bool(b) else 0.0


def advection(case, call):
    D = load(case, 'dyn3d', call)
    m = 'WRFFluxFormAdvection'
    ov = {f'{m}.{k}': jl(D(d)) for k, d in [('u', 'u'), ('v', 'v'), ('w', 'w'), ('theta_p', 't'), ('ru', 'ru'),
                                             ('rv', 'rv'), ('ww', 'wwE'), ('mut', 'mut'), ('c1h', 'c1h'), ('c2h', 'c2h'),
                                             ('rdnw', 'rdnw'), ('rdn', 'rdn'), ('fnm', 'fnm'), ('fnp', 'fnp'),
                                             ('msftx', 'msftx'), ('msfux', 'msfux'), ('msfvx', 'msfvx'), ('msfvy', 'msfvy')]}
    ov.update({f'{m}.rdx': float(D('rdx')), f'{m}.rdy': float(D('rdy'))})
    ov.update({f'{m}.{k}': flag(D(k)) for k in ('open_xs', 'open_xe', 'open_ys', 'open_ye')})
    asserts = [check(m, 'adv_theta', 'x,y,l', D('adv_t'), 0.0), check(m, 'adv_u', 'xs,y,l', D('adv_u'), 0.0),
               check(m, 'adv_v', 'x,ys,l', D('adv_v'), 0.0), check(m, 'adv_w', 'x,y,ln', D('adv_w'), 0.0)]
    what = ('advect_scalar (theta), advect_u, advect_v and advect_w, each the dumped ru/rv/rw/t_tend after minus '
            'before the call (rk_tendency, module_em.F)')
    return D, ov, asserts, what


def pressure_gradient(case, call):
    D = load(case, 'dyn3d', call)
    m = 'WRFHorizontalPressureGradient'
    ov = {f'{m}.{k}': jl(D(k)) for k in ['ph', 'php', 'alt', 'al', 'p', 'pb', 'mu', 'muu', 'muv', 'cqu', 'cqv', 'c1h',
                                          'c2h', 'fnm', 'fnp', 'rdnw', 'msfux', 'msfuy', 'msfvx', 'msfvy']}
    ov.update({f'{m}.{k}': float(D(k)) for k in ['rdx', 'rdy', 'cf1', 'cf2', 'cf3']})
    asserts = [check(m, 'pg_u', 'xs,y,l', D('pg_u'), 0.0), check(m, 'pg_v', 'x,ys,l', D('pg_v'), 0.0)]
    what = 'horizontal_pressure_gradient, the dumped ru_tend/rv_tend after minus before the call (rk_tendency)'
    return D, ov, asserts, what


def vertical_mass_flux(case, call):
    W = load(case, 'ww_cp', call)
    m = 'WRFVerticalMassFlux'
    dnw = np.asarray(W('dnw'))
    znw = np.concatenate([[1.0], 1.0 + np.cumsum(dnw)])
    ov = {f'{m}.{k}': jl(W(k)) for k in ['ru', 'rv', 'c1h', 'dnw', 'msftx']}
    ov.update({f'{m}.{k}': float(W(k)) for k in ['rdx', 'rdy']})
    ov[f'{m}.znw'] = znw.tolist()
    # ww is a sum of divergences that nearly cancel near rest (hill2d call 2: |ww| 1.6e-6 Pa/s from terms of
    # ~50 Pa/s), so the bound is relative to the size of one summed term, rdx max|ru| max|dnw|, when that is larger
    term = float(W('rdx')) * float(np.abs(W('ru')).max()) * float(np.abs(dnw).max())
    asserts = [check(m, 'ww', 'x,y,ln', W('ww'), term)]
    what = ('calc_ww_cp (rk_step_prep, module_em.F): its inputs ru, rv and its output ww. The bound is 1e-9 times the '
            'larger of max|ww| and the size of one summed divergence term, rdx max|ru| max|dnw| (%.3g Pa/s here), since '
            'ww is a running sum of terms that nearly cancel when the flow is near rest' % term)
    return W, ov, asserts, what


def equation_of_state(case, call):
    P = load(case, 'p_rho_phi', call)
    m = 'WRFEquationOfState'
    assert int(P('hypsometric_opt')) == 1 and int(P('use_theta_m')) == 1 and bool(P('non_hydrostatic'))
    nx, nl, ny = P('t').shape
    assert (int(P('its')), int(P('itf')), int(P('jts')), int(P('jtf'))) == (1, nx, 1, ny), 'p_rho_phi tile is not the domain'
    ov = {f'{m}.{k}': jl(P(d)) for k, d in [('ph', 'ph'), ('alb', 'alb'), ('pb', 'pb'), ('theta_p', 't'), ('mu', 'mu'),
                                             ('muts', 'muts'), ('c1h', 'c1h'), ('c2h', 'c2h'), ('rdnw', 'rdnw')]}
    for k, ref in [('p0', 100000.0), ('t0', 300.0), ('r_d', 287.0)]:
        assert float(P(k)) == ref, k
    asserts = [check(m, 'al', 'x,y,l', P('al'), 0.0), check(m, 'p', 'x,y,l', P('p'), 0.0)]
    what = ('calc_p_rho_phi after the acoustic steps of the stage (solve_em): its inputs ph_2, alb, pb, t_2, mu_2, '
            'muts and its outputs al and p')
    return P, ov, asserts, what


def geopotential(case, call):
    D = load(case, 'dyn3d', call)
    m = 'WRFGeopotentialTendency'
    ov = {f'{m}.{k}': jl(D(d)) for k, d in [('u', 'u'), ('v', 'v'), ('w', 'w'), ('ww', 'wwE'), ('ph', 'ph'), ('phb', 'phb'),
                                             ('mut', 'mut'), ('muu', 'muu'), ('muv', 'muv'), ('c1f', 'c1f'), ('c2f', 'c2f'),
                                             ('fnm', 'fnm'), ('fnp', 'fnp'), ('rdnw', 'rdnw'), ('msftx', 'msftx'),
                                             ('msfty', 'msfty'), ('msfux', 'msfux'), ('msfvy', 'msfvy')]}
    ov.update({f'{m}.{k}': float(D(k)) for k in ['rdx', 'rdy', 'cf1', 'cf2', 'cf3', 'cfn', 'cfn1']})
    ov.update({f'{m}.{k}': flag(D(k)) for k in ('open_xs', 'open_xe', 'open_ys', 'open_ye')})
    asserts = [check(m, 'ph_tend', 'x,y,ln', D('rhs_ph'), 0.0)]
    what = 'rhs_ph, the dumped ph_tend after minus before the call (rk_tendency; ph_old is ph there)'
    return D, ov, asserts, what


def buoyancy(case, call):
    D = load(case, 'dyn3d', call)
    m = 'WRFVerticalPressureGradientBuoyancy'
    ov = {f'{m}.{k}': jl(D(k)) for k in ['p', 'cqw', 'mu', 'mub', 'c1f', 'c2f', 'rdn', 'rdnw', 'msfty']}
    ov.update({f'{m}.{k}': float(D(k)) for k in ['cf1', 'cf2', 'cf3']})
    assert float(D('g')) == 9.81
    asserts = [check(m, 'pgb_w', 'x,y,ln', D('pgb_w'), 0.0)]
    what = ('pg_buoy_w, the dumped rw_tend after minus before the call (rk_tendency), with cqw taped before the call '
            '(the routine overwrites it with cq1)')
    return D, ov, asserts, what


def coriolis_curvature(case, call):
    D = load(case, 'dyn3d', call)
    m = 'WRFCoriolisCurvature'
    ov = {f'{m}.{k}': jl(D(k)) for k in ['u', 'v', 'ru', 'rv', 'rw', 'f', 'e', 'sina', 'cosa', 'fnm', 'fnp', 'msftx',
                                          'msfty', 'msfux', 'msfuy', 'msfvx', 'msfvy']}
    ov.update({f'{m}.{k}': float(D(k)) for k in ['rdx', 'rdy', 'cf1', 'cf2', 'cf3']})
    ov.update({f'{m}.{k}': flag(D(k)) for k in ('open_xs', 'open_xe', 'open_ys', 'open_ye')})
    # Each dumped term is rw_tend (ru_tend, rv_tend) after the call minus before it, so it is resolved only to
    # the round-off of the tendency already accumulated (adv + pg [+ pgb] [+ cor]): the bound is 1e-9 times the
    # larger of the term and that running sum.
    before = {'cor': {'u': D('adv_u') + D('pg_u'), 'v': D('adv_v') + D('pg_v'), 'w': D('adv_w') + D('pgb_w')}}
    before['curv'] = {c: before['cor'][c] + D(f'cor_{c}') for c in 'uvw'}
    asserts = [check(m, f'{t}_{c}', sh, D(f'{t}_{c}'), float(np.abs(before[t][c]).max())) for t in ('cor', 'curv')
               for c, sh in (('u', 'xs,y,l'), ('v', 'x,ys,l'), ('w', 'x,y,ln'))]
    what = ('coriolis and curvature, the dumped ru/rv/rw_tend after minus before each call (rk_tendency; '
            'map_proj 0, so the normal-code branch of curvature). Since each dumped term is the difference of the '
            'accumulated tendency across the call, it is resolved only to the round-off of the tendency already '
            'accumulated (advection, pressure gradient, buoyancy, and Coriolis before curvature), which on the '
            'nearly resting em_grav2d_x state is 1e-13 against a curvature term of 1e-6; each bound is therefore 1e-9 '
            'times the larger of the term and that running sum')
    return D, ov, asserts, what


COMPONENTS = {
    'flux_form_advection.esm': ('WRFFluxFormAdvection', advection, 'adv', 'dyn3d'),
    'horizontal_pressure_gradient.esm': ('WRFHorizontalPressureGradient', pressure_gradient, 'pg', 'dyn3d'),
    'vertical_mass_flux.esm': ('WRFVerticalMassFlux', vertical_mass_flux, 'ww', 'ww_cp'),
    'equation_of_state.esm': ('WRFEquationOfState', equation_of_state, 'eos', 'p_rho_phi'),
    'geopotential_tendency.esm': ('WRFGeopotentialTendency', geopotential, 'ph', 'dyn3d'),
    'vertical_pressure_gradient_buoyancy.esm': ('WRFVerticalPressureGradientBuoyancy', buoyancy, 'pgb', 'dyn3d'),
    'coriolis_curvature.esm': ('WRFCoriolisCurvature', coriolis_curvature, 'rot', 'dyn3d'),
}


def main(only=None):
    for fname, (model, fn, prefix, dump) in COMPONENTS.items():
        if only and fname not in only:
            continue
        path = os.path.join(COMP, fname)
        doc = json.load(open(path))
        tests = {t['id']: t for t in doc['models'][model].get('tests', [])}
        for case, (bx, by, cdesc) in CASES.items():
            if ONLY and case not in ONLY:
                continue
            for call in CALLS:
                D, ov, asserts, what = fn(case, call)
                tid = f'{prefix}_{case}_call{call}'
                tests[tid] = {
                    'id': tid,
                    'description': (f'Reference: WRF 4.8 r8 build (gfortran -fdefault-real-8; {BUILD.get(case, "code/.build-cache/wrf-r8-grav2d")}, '
                                    f'ctessum-claude/WRF earthsciml-instrumented), {cdesc}, dump call {call} = '
                                    f'{CALL_DESC[call]}; the \'{dump}\' dump of {what}. Lateral rules injected: '
                                    f'grids/wrf_arw_c {bx} along x, {by} along y. '
                                    f'{"Map factors vary (see above). " if case in ROTATING else "Every map factor is 1. "}Each assertion '
                                    f'is the Linf error over the whole field, bounded by {REL:g} times the largest '
                                    f'|WRF value| of that field (the rel 1e-9 convention for double-precision '
                                    f'references, applied to the field rather than per point so values passing through '
                                    f'zero do not need a separate floor). Filled by tools/fill_wrf_arw_3d_tests.py.'),
                    'time_span': {'start': 0.0, 'end': 0.0},
                    'operator_imports': [{'ref': '${ESD_ROOT}/grids/wrf_arw_c/' + r + '.esm',
                                          'bindings': {'NX': NXYL[0], 'NY': NXYL[1], 'NLEV': NXYL[2]}} for r in rules(bx, by)],
                    'parameter_overrides': ov,
                    'assertions': asserts,
                }
                sizes = D('t').shape if fname != 'vertical_mass_flux.esm' else D('ww').shape
                tests[tid]['_shape'] = list(sizes)
        doc['models'][model]['tests'] = list(tests.values())
        # NX, NY, NLEV: one domain size per document; every case must agree with the declared defaults
        shapes = {tuple(t.pop('_shape')) for t in doc['models'][model]['tests'] if '_shape' in t}
        print(fname, 'test shapes (NX, NLEV|NLEV+1, NY):', shapes)
        json.dump(doc, open(path, 'w'), indent=1)
        open(path, 'a').write('\n')


COUPLINGS = {  # document: cases
    'eqweather_dry_ideal.esm': ['qss_open', 'qss_rot_open', 'hill3d_nd'],
    'eqweather_dry_ideal_periodic.esm': ['grav2d', 'qss_periodic', 'qss_rot_periodic'],
}
COUPLED_CALLS = [(2, 1), (3, 2)]  # (dyn3d/ww_cp call n, p_rho_phi call n-1): the same state, checked bit for bit


def coupled(case, call, pcall):
    D = load(case, 'dyn3d', call)
    W = load(case, 'ww_cp', call)
    P = load(case, 'p_rho_phi', pcall)
    h = 'EqWeatherDryIdeal'
    for k in ('ph', 't', 'mu', 'pb'):  # the state calc_p_rho_phi left is the state rk_tendency reads
        assert np.array_equal(D(k), P(k)), (case, call, k)
    ov = {f'{h}.{k}': jl(D(d)) for k, d in [('u', 'u'), ('v', 'v'), ('w', 'w'), ('theta_p', 't'), ('ph', 'ph'), ('mu', 'mu'),
                                             ('ru', 'ru'), ('rv', 'rv'), ('mut', 'mut'), ('muu', 'muu'), ('muv', 'muv'),
                                             ('pb', 'pb'), ('cqu', 'cqu'), ('cqv', 'cqv'), ('c1h', 'c1h'), ('c2h', 'c2h'),
                                             ('rdnw', 'rdnw'), ('rdn', 'rdn'), ('fnm', 'fnm'), ('fnp', 'fnp'),
                                             ('msftx', 'msftx'), ('msfux', 'msfux'), ('msfuy', 'msfuy'), ('msfvx', 'msfvx'),
                                             ('msfvy', 'msfvy'), ('rw', 'rw'), ('mub', 'mub'), ('cqw', 'cqw'),
                                             ('c1f', 'c1f'), ('c2f', 'c2f'), ('msfty', 'msfty'), ('f', 'f'), ('e', 'e'),
                                             ('sina', 'sina'), ('cosa', 'cosa')]}
    ov.update({f'{h}.{k}': jl(P(k)) for k in ('muts', 'phb', 'alb')})
    dnw = np.asarray(W('dnw'))
    ov[f'{h}.dnw'] = dnw.tolist()
    ov[f'{h}.znw'] = np.concatenate([[1.0], 1.0 + np.cumsum(dnw)]).tolist()
    ov.update({f'{h}.{k}': float(D(k)) for k in ('rdx', 'rdy', 'cf1', 'cf2', 'cf3', 'cfn', 'cfn1')})
    ov.update({f'{h}.{k}': flag(D(k)) for k in ('open_xs', 'open_xe', 'open_ys', 'open_ye')})
    assert np.array_equal(D('phb'), P('phb'))
    term = float(D('rdx')) * float(np.abs(D('ru')).max()) * float(np.abs(dnw).max())
    asserts = [check(h, 'ru_tend_dyn', 'xs,y,l', D('adv_u') + D('pg_u') + D('cor_u') + D('curv_u'), 0.0),
               check(h, 'rv_tend_dyn', 'x,ys,l', D('adv_v') + D('pg_v') + D('cor_v') + D('curv_v'), 0.0),
               check(h, 'rw_tend_dyn', 'x,y,ln', D('adv_w') + D('pgb_w') + D('cor_w') + D('curv_w'), 0.0),
               check(h, 't_tend_dyn', 'x,y,l', D('adv_t'), 0.0),
               check(h, 'ph_tend_dyn', 'x,y,ln', D('rhs_ph'), 0.0)]
    a = check('Eos', 'p', 'x,y,l', D('p'), 0.0); a['variable'] = 'Eos.p'; asserts.append(a)
    a = check('Vmf', 'ww', 'x,y,ln', D('wwE'), term); a['variable'] = 'Vmf.ww'; asserts.append(a)
    return ov, asserts, term


def main_couplings():
    for fname, cases in COUPLINGS.items():
        path = os.path.join(HERE, '..', 'couplings', fname)
        doc = json.load(open(path))
        host = doc['models']['EqWeatherDryIdeal']
        tests = {t['id']: t for t in host.get('tests', [])}
        for case in cases:
            if ONLY and case not in ONLY:
                continue
            bx, by, cdesc = CASES[case]
            for call, pcall in COUPLED_CALLS:
                ov, asserts, term = coupled(case, call, pcall)
                tid = f'dry_{case}_call{call}'
                tests[tid] = {
                    'id': tid,
                    'description': (f'Reference: WRF 4.8 r8 build (gfortran -fdefault-real-8; {BUILD.get(case, "code/.build-cache/wrf-r8-grav2d")}, '
                                    f'ctessum-claude/WRF earthsciml-instrumented), {cdesc}. Inputs: the state rk_tendency read at '
                                    f'dump call {call} ({CALL_DESC[call]}; the \'dyn3d\' dump), the base state and muts of the '
                                    f'calc_p_rho_phi call that produced it (\'p_rho_phi\' call {pcall}; ph, t, mu, pb agree bit for '
                                    f'bit) and the eta weights of calc_ww_cp (\'ww_cp\' call {call}). NOT inputs: alpha, alpha\', p\' '
                                    f'(diagnosed here by Eos) and Omega (diagnosed by Vmf), so the assertions on the tendencies '
                                    f'check the chain. Expected: ru_tend_dyn = WRF adv_u + pg_u + cor_u + curv_u, rv_tend_dyn = '
                                    f'adv_v + pg_v + cor_v + curv_v, rw_tend_dyn = adv_w + pgb_w + cor_w + curv_w, t_tend_dyn = '
                                    f'adv_t, ph_tend_dyn = rhs_ph (each the dumped tendency after minus before the routine; their '
                                    f'sums are everything rk_tendency adds to ru/rv/rw/ph/t_tend, its diffusion and damping going to '
                                    f'the separate *_tendf arrays), Eos.p = WRF p and Vmf.ww = WRF wwE. Each bound is {REL:g} times the largest |WRF '
                                    f'value| of the field (for ww, of one summed divergence term, %.3g Pa/s, when larger). '
                                    f'{"Map factors vary. " if case in ROTATING else "Every map factor is 1. "}Filled by tools/fill_wrf_arw_3d_tests.py.' % term),
                    'time_span': {'start': 0.0, 'end': 0.0},
                    'parameter_overrides': ov,
                    'assertions': asserts,
                }
        host['tests'] = list(tests.values())
        json.dump(doc, open(path, 'w'), indent=1)
        open(path, 'a').write('\n')
        print(fname, len(host['tests']), 'tests')


if __name__ == '__main__':
    only = os.environ.get('FILL_ONLY')
    main(only.split(',') if only else None)
    if not only:
        main_couplings()
