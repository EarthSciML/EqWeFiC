#!/usr/bin/env python3
"""Fill the acoustic-step tests of components/atmospheric_dynamics/wrf_arw_3d from r8 WRF small-step dumps.

usage: fill_wrf_acoustic_tests.py [<data-dir>]

<data-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_small_step. Its runs/<case>/dumps
hold the 'ss_prep', 'small_step' and 'ss_finish' dumps of the ctessum-claude/WRF fork (branch earthsciml-instrumented,
67de9ffb; data/eqwefic/notes/wrf_small_step_dumps.md).

This only extracts numbers. Each acoustic routine is a forward (or, for advance_w, off-centred implicit) update
x_new = x_old + dts (slow + fast), so the fast tendency WRF applied in a substep is (x_new - x_old)/dts minus the
stage's slow tendency, both dumped; the inputs of the leaf are the dumped small-step state the routine read and the
coefficients small_step_prep/calc_coef_w hold over the stage (ss_prep). For advance_w the leaf is evaluated at the
off-centred state theta x_new + (1 - theta) x_old, theta = (1 + epssm)/2, the state WRF's implicit step evaluates
its terms at (t_2ave, muave and the epssm weights of advance_w); the phi it compares against has WRF's mu* / mu_ts
inconsistency removed (see acoustic_vertical.esm). Since the expected tendency is a difference of two states over dts
less the slow tendency, it is resolved only to about one ulp of the larger of those; where the fast tendency is far
smaller than the slow one (the first substep from rest, when the predictor's pressure gradient is nearly all of it), the
bound is 1e-9 times the slow tendency's max instead of the field's. Tests are replaced by id.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fill_wrf_arw_3d_tests import NXYL, REL, check, jl, rules  # noqa: E402

DATA = sys.argv[1] if len(sys.argv) > 1 else '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_small_step'
HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.join(HERE, '..', 'components', 'atmospheric_dynamics', 'wrf_arw_3d')

CASES = {
    'grav2d_nodamp': ('grav2d_nodiff_nodamp', 'periodic', 'periodic',
                      'em_grav2d_x (the dry 2-D gravity-wave case, flat, periodic x and y, run with NY 9 identical rows), NX 10, NY 9, NLEV 8, dx 100 m, dt 1 s, diff_opt 0, smdiv 0, emdiv 0'),
    'grav2d': ('grav2d_nodiff', 'periodic', 'periodic',
               'em_grav2d_x as grav2d_nodamp but with WRF\'s default acoustic damping, smdiv 0.1 and emdiv 0.01'),
    'qss_periodic': ('qss_periodic_noemdiv', 'periodic', 'periodic',
                     'em_quarter_ss dry (warm bubble in a sheared sounding) with periodic x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, smdiv 0.1, emdiv 0'),
    'qss_open': ('qss_open_noemdiv', 'open', 'open', 'em_quarter_ss dry as qss_periodic but with open x and y'),
    'qss_periodic_em': ('qss_periodic', 'periodic', 'periodic',
                        'em_quarter_ss dry with periodic x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, WRF\'s default '
                        'acoustic damping smdiv 0.1 and emdiv 0.01 (and diff_opt 2, damp_opt 2, which enter only the slow '
                        'tendencies)'),
    'qss_open_em': ('qss_open', 'open', 'open', 'em_quarter_ss dry as qss_periodic_em but with open x and y'),
    'hill2d': ('hill2d_nd', 'open', 'open',
               'em_hill2d_x (ideal_case 1: 10 m/s over a bell-shaped ridge, ht = 100 m/(1 + ((i - icm)/5)^2), 50 to 100 m '
               'over the domain; the 2-D case run with NY 9 identical rows) with open x AND y, hybrid_opt 2 (c1h up to '
               '1.49 near the ground), NX 10, NY 9, NLEV 8, dx 2 km, dt 20 s, diff_opt 0, damp_opt 0, WRF\'s default '
               'acoustic damping smdiv 0.1, emdiv 0.01'),
    'hill3d': ('hill3d_nd', 'open', 'open',
               'em_quarter_ss made dry over an isolated 3-D bell-shaped hill (ideal.exe with ESM_IDEAL_HILL=500: ht = '
               '500 m/(1 + r^2/(2 dx)^2)^1.5, 10 to 500 m), hybrid_opt 2 (c1h up to 1.6 near the ground), open x and y, '
               'NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, diff_opt 0, damp_opt 0, smdiv 0.1, emdiv 0.01'),
    'qss_rot': ('qss_rot_open_noemdiv', 'open', 'open',
                'em_quarter_ss dry with open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, smdiv 0.1, emdiv 0, initialised '
                'by ideal.exe with ESM_IDEAL_ROT set: smooth NON-UNIFORM conformal map factors (msftx = msfty from 0.95 to '
                '1.047, each evaluated at its own staggered point), a varying Coriolis pair and a grid rotation'),
    'qss_rot_em': ('qss_rot_open', 'open', 'open',
                   'em_quarter_ss dry as qss_rot (ESM_IDEAL_ROT map factors) with WRF\'s default acoustic damping smdiv '
                   '0.1 and emdiv 0.01 (and diff_opt 2, damp_opt 2, which enter only the slow tendencies)'),
}
TERRAIN = ('hill2d', 'hill3d')  # runs of code/.build-cache/wrf-r8-terrain (ctessum-claude/WRF cf092a53)
ROT = ('qss_rot', 'qss_rot_em')  # runs of code/.build-cache/wrf-r8-tendf (ctessum-claude/WRF 380e4cf8), data/eqwefic/wrf_small_step/run_rot.sh
# substep -> (step, stage, iteration) for time_step_sound 6: 1 + 3 + 6 substeps a step
SUB = {}
n = 0
for step in (1, 2):
    for stage, m in ((1, 1), (2, 3), (3, 6)):
        for it in range(1, m + 1):
            n += 1
            SUB[n] = (step, stage, it)
CALLS = [1, 3, 8, 13]


def load(run, name, call):
    v = json.load(open(f'{DATA}/runs/{run}/dumps/esm_dump_{name}_{call}.json'))['vars']

    def A(k):
        x = v[k]
        a = np.array(x['data'], dtype=float)
        return a.reshape(x['shape'], order='F') if x['shape'] else a.ravel()[0]
    return A


def where(call):
    step, stage, it = SUB[call]
    return (f'acoustic substep {call} (step {step}, RK stage {stage}, substep {it}); the \'small_step\' dump of that '
            f'substep and the \'ss_prep\' dump of its stage (call {3 * (step - 1) + stage})')


def dumps(run, call):
    step, stage, _ = SUB[call]
    return load(run, 'small_step', call), load(run, 'ss_prep', 3 * (step - 1) + stage)


def pressure(run, call):
    S, Q = dumps(run, call)
    m = 'WRFAcousticPressure'
    ov = {f'{m}.mu_pp': jl(S('mut_mu')), f'{m}.t_pp': jl(S('mut_t')), f'{m}.ph_pp': jl(S('w_ph')),
          f'{m}.muts': jl(S('mut_muts')), f'{m}.pm1': jl(S('in_pm1')), f'{m}.theta_s': jl(Q('t_save')),
          f'{m}.alt': jl(Q('alt')), f'{m}.c2a': jl(Q('c2a')), f'{m}.c1h': jl(Q('c1h')), f'{m}.c2h': jl(Q('c2h')),
          f'{m}.rdnw': jl(Q('rdnw')), f'{m}.smdiv': float(Q('smdiv'))}
    asserts = [check(m, 'al_pp', 'x,y,l', S('prho_al'), 0.0), check(m, 'p_pp', 'x,y,l', S('prho_pm1'), 0.0),
               check(m, 'p_div', 'x,y,l', S('prho_p'), 0.0)]
    what = ('calc_p_rho after advance_w: its inputs mu, t, ph (mut_mu, mut_t, w_ph), muts and the previous pm1, its '
            'outputs al, p (damped) and pm1 (undamped)')
    return ov, asserts, what


def theta(run, call):
    S, Q = dumps(run, call)
    m = 'WRFAcousticTheta'
    dts = float(S('dts_rk'))
    ref = (S('mut_t') - S('in_t')) / dts - Q('msfty')[:, None, :] * Q('t_tend')
    ov = {f'{m}.u_pp': jl(S('uv_u')), f'{m}.v_pp': jl(S('uv_v')), f'{m}.ww_pp': jl(S('mut_ww')),
          f'{m}.theta_s': jl(Q('t_save'))}
    ov.update({f'{m}.{k}': jl(Q(k)) for k in ['msftx', 'msfty', 'fnm', 'fnp', 'rdnw']})
    ov.update({f'{m}.{k}': float(Q(k)) for k in ['rdx', 'rdy', 'cf1', 'cf2', 'cf3']})
    asserts = [check(m, 'dtheta_fast', 'x,y,l', ref, float(np.abs(Q('t_tend')).max()))]
    what = ('advance_mu_t\'s theta update: inputs u, v after advance_uv (uv_u, uv_v), ww after advance_mu_t (mut_ww) '
            'and t_save; expected (mut_t - in_t)/dts - msfty t_tend')
    return ov, asserts, what


def vertical(run, call):
    S, Q = dumps(run, call)
    m = 'WRFAcousticVertical'
    dts = float(S('dts_rk'))
    th = 0.5 * (1.0 + float(Q('epssm')))
    g = float(Q('g'))
    c1f, c2f = Q('c1f'), Q('c2f')
    msfty, mut, muts = Q('msfty'), Q('mut'), S('mut_muts')
    mf = lambda mu: c1f[None, :, None] * mu[:, None, :] + c2f[None, :, None]
    # WRF's phi after advance_w divides the new W by muts; the tridiagonal that produced that W used mut
    ph_eff = S('w_ph') - dts * th * g * msfty[:, None, :] * S('w_w') * (1.0 / mf(muts) - 1.0 / mf(mut))
    ph_eff[:, 0, :] = S('w_ph')[:, 0, :]
    avg = lambda new, old: th * new + (1.0 - th) * old
    ref_w = (S('w_w') - S('in_w')) / dts - Q('rw_tend')
    ref_w[:, 0, :] = 0.0  # the ground interface: kinematic boundary condition, imposed diagnostically
    ref_ph = (ph_eff - S('in_ph')) / dts - msfty[:, None, :] * Q('ph_tend') / mf(mut)
    ref_ph[:, 0, :] = 0.0
    ov = {f'{m}.w_pp': jl(avg(S('w_w'), S('in_w'))), f'{m}.ph_pp': jl(avg(ph_eff, S('in_ph'))),
          f'{m}.t_pp': jl(avg(S('mut_t'), S('in_t'))), f'{m}.mu_pp': jl(avg(S('mut_mu'), S('in_mu'))),
          f'{m}.ww_pp': jl(S('mut_ww')), f'{m}.ph_s': jl(Q('ph_save')), f'{m}.theta_s': jl(Q('t_save')),
          f'{m}.muts': jl(muts)}
    ov.update({f'{m}.{k}': jl(Q(k)) for k in ['phb', 'alt', 'c2a', 'cqw', 'mut', 'c1h', 'c2h', 'c1f', 'c2f', 'rdnw',
                                              'rdn', 'fnm', 'fnp', 'msfty']})
    ov.update({f'{m}.{k}': float(Q(k)) for k in ['cf1', 'cf2', 'cf3']})
    slow_ph = msfty[:, None, :] * Q('ph_tend') / mf(mut)
    asserts = [check(m, 'dw_fast', 'x,y,ln', ref_w, float(np.abs(Q('rw_tend')).max())),
               check(m, 'dph_fast', 'x,y,ln', ref_ph, float(np.abs(slow_ph).max()))]
    what = ('advance_w: inputs the off-centred state theta new + (1 - theta) old of w, ph, t and mu (theta = (1 + '
            'epssm)/2; new = w_w, w_ph, mut_t, mut_mu, old = in_*), ww after advance_mu_t, the stage\'s ph_save, '
            't_save, c2a, alt, mut and the current muts; expected (w_w - in_w)/dts - rw_tend and (ph - in_ph)/dts - '
            'msfty ph_tend/(c1f mut + c2f), with ph = w_ph less WRF\'s mu*/mu_ts difference (acoustic_vertical.esm), '
            'both 0 at the ground interface')
    return ov, asserts, what


def momentum(run, call):
    """advance_uv's pressure-gradient force is horizontal_pressure_gradient on the small-step perturbations."""
    S, Q = dumps(run, call)
    m = 'WRFHorizontalPressureGradient'
    dts = float(S('dts_rk'))
    emdiv = float(Q('emdiv'))
    em_u = em_v = 0.0
    if emdiv:  # the terrain runs: take advance_uv's external-mode filter line out (see filter_em)
        mudf = S('in_mudf')
        em_u = (Q('c1h')[None, :, None] * (-emdiv / float(Q('rdx')) * face_diff(mudf, False) / Q('msfuy'))[:, None, :]
                / dts)
        em_v = (Q('c1h')[None, :, None] * (-emdiv / float(Q('rdy')) * face_diff(mudf.T, False).T
                                          * Q('msfvx_inv'))[:, None, :] / dts)
        assert [c for c in CASES.values() if c[0] == run][0][1] == 'open', run
    ov = {f'{m}.ph': jl(S('in_ph')), f'{m}.p': jl(S('in_p')), f'{m}.al': jl(S('in_al')), f'{m}.mu': jl(S('in_mu'))}
    ov.update({f'{m}.{k}': jl(Q(k)) for k in ['php', 'alt', 'pb', 'muu', 'muv', 'cqu', 'cqv', 'c1h', 'c2h', 'fnm',
                                              'fnp', 'rdnw', 'msfux', 'msfuy', 'msfvx', 'msfvy']})
    ov.update({f'{m}.{k}': float(Q(k)) for k in ['rdx', 'rdy', 'cf1', 'cf2', 'cf3']})
    asserts = [check(m, 'pg_u', 'xs,y,l', (S('uv_u') - S('in_u')) / dts - Q('ru_tend') - em_u,
                     float(np.abs(Q('ru_tend')).max())),
               check(m, 'pg_v', 'x,ys,l', (S('uv_v') - S('in_v')) / dts - Q('rv_tend') - em_v,
                     float(np.abs(Q('rv_tend')).max()))]
    what = ('advance_uv' + (' with emdiv 0' if not emdiv else
                            ' with its external-mode filter increment c1h mudf_xy/dts (emdiv %g) taken out of the '
                            'expected force (the line filter_em checks against WRF\'s own increment)' % emdiv) + ': the small-step ph, p (damped), al and mu it reads (in_*) and the stage\'s php, '
            'alt, pb and muu/muv; expected (uv_u - in_u)/dts - ru_tend, and the same for v. advance_uv\'s force is '
            'exactly this component evaluated on the small-step perturbations with the predictor\'s coefficients')
    return ov, asserts, what


def face_diff(m, periodic):
    """m[i] - m[i-1] on the NX+1 faces along the first axis: the periodic wrap at the edge faces, or 0 there
    (WRF's i_start_up/i_end_up leave an open edge face out of advance_uv)."""
    m = np.asarray(m)
    d = np.concatenate([m[:1] - m[-1:], m[1:] - m[:-1], m[:1] - m[-1:]])
    if not periodic:
        d[0] = 0.0
        d[-1] = 0.0
    return d


# the run that differs from a case's run only in emdiv = 0: at call 2 (the first substep of step 1's stage 2) both read
# identical inputs, since stage 1's single substep has mudf = 0 and no smdiv history, so their u and v after advance_uv
# differ by exactly WRF's filter increment
EM_OFF = {'grav2d': 'grav2d_nodiff_smdivonly', 'qss_periodic_em': 'qss_periodic_noemdiv', 'qss_open_em': 'qss_open_noemdiv',
          'qss_rot_em': 'qss_rot_open_noemdiv'}
EM_CALLS = [1, 2, 8, 12]


def filter_em(run, call):
    """advance_uv's external-mode filter: c1h(k) mudf_xy(i) added to u per substep, from the dumped mudf."""
    S, Q = dumps(run, call)
    step, stage, it = SUB[call]
    m = 'WRFExternalModeFilter'
    dts = float(S('dts_rk'))
    emdiv = float(Q('emdiv'))
    assert emdiv > 0.0, run
    periodic = [c for c in CASES.values() if c[0] == run][0][1] == 'periodic'
    c1h = np.asarray(Q('c1h'))
    mudf = S('in_mudf')
    off = [v for k, v in EM_OFF.items() if CASES[k][0] == run]
    if call == 2:
        off = off[0]
        # WRF's own increment: u (and v) after advance_uv, less the same from the emdiv = 0 run
        O = load(off, 'small_step', call)
        assert np.array_equal(O('in_mudf'), mudf) and np.array_equal(O('in_u'), S('in_u')), (run, off)
        em_u = (S('uv_u') - O('uv_u')) / dts
        em_v = (S('uv_v') - O('uv_v')) / dts
        src = (f'expected em_u = (u after advance_uv - the same in run {off}, identical but for emdiv = 0) / dts, '
               f'WRF\'s own filter increment, and the same for v')
    else:
        # WRF: mudf_xy(i) = -emdiv dx (mudf(i,j) - mudf(i-1,j)) / msfuy(i,j); u += c1h(k) mudf_xy(i), over the substep dts
        xu = -emdiv / float(Q('rdx')) * face_diff(mudf, periodic) / Q('msfuy')
        yv = -emdiv / float(Q('rdy')) * face_diff(mudf.T, periodic).T * Q('msfvx_inv')
        em_u = c1h[None, :, None] * xu[:, None, :] / dts
        em_v = c1h[None, :, None] * yv[:, None, :] / dts
        src = ('expected em_u = c1h(k) mudf_xy(i) / dts with mudf_xy(i) = -emdiv dx (mudf(i) - mudf(i-1)) / msfuy, '
               'advance_uv\'s line applied to the dumped mudf (WRF does not dump mudf_xy; at call 2 the same line '
               'matches WRF\'s own increment to 4e-13 of the field), and the same for v with dy and msfvx_inv')
    ov = {f'{m}.mudf': jl(mudf), f'{m}.dts': dts, f'{m}.emdiv': emdiv,
          f'{m}.c1h': jl(c1h), f'{m}.rdx': float(Q('rdx')), f'{m}.rdy': float(Q('rdy')),
          f'{m}.msfuy': jl(Q('msfuy')), f'{m}.msfvx': jl(Q('msfvx'))}
    zero = not np.any(mudf)
    floor = 1.0 if zero else 0.0
    if call == 2:  # a difference of two u fields, resolved to ~1e-13 of max|u| / dts rather than of the increment
        floor = 1e-4 * max(float(np.abs(S('uv_u')).max()), float(np.abs(S('uv_v')).max())) / dts
    asserts = [check(m, 'em_u', 'xs,y,l', em_u, floor), check(m, 'em_v', 'x,ys,l', em_v, floor)]
    what = ('advance_uv\'s external-mode filter: input mudf = the dumped in_mudf, advance_mu_t\'s column-mass tendency of '
            'the previous substep of the step, which WRF carries across RK stages (small_step_prep zeroes it only at '
            'rk_step 1); ' + src + ('; mudf is 0 here, so every expected value is 0, bounded absolutely by 1e-9' if zero else ''))
    return ov, asserts, what


def mass(run, call):
    """advance_mu_t's dmdt and ww are calc_ww_cp of the CURRENT full mass fluxes U* + U''."""
    S, Q = dumps(run, call)
    m = 'WRFVerticalMassFlux'
    assert np.all(Q('mu_tend') == 0.0), run
    assert run in [CASES[c][0] for c in ROT] or (np.all(Q('msftx') == 1.0) and np.all(Q('msfty') == 1.0)), run
    c1h, c2h = Q('c1h'), Q('c2h')
    ru = S('uv_u') + (c1h[None, :, None] * Q('muu')[:, None, :] + c2h[None, :, None]) * Q('u_save') / Q('msfuy')[:, None, :]
    rv = S('uv_v') + (c1h[None, :, None] * Q('muv')[:, None, :] + c2h[None, :, None]) * Q('v_save') * Q('msfvx_inv')[:, None, :]
    dnw = np.asarray(Q('dnw'))
    ov = {f'{m}.ru': jl(ru), f'{m}.rv': jl(rv), f'{m}.c1h': jl(c1h), f'{m}.dnw': jl(dnw), f'{m}.msftx': jl(Q('msftx')),
          f'{m}.msfty': jl(Q('msfty')),
          f'{m}.znw': np.concatenate([[1.0], 1.0 + np.cumsum(dnw)]).tolist()}
    ov.update({f'{m}.{k}': float(Q(k)) for k in ['rdx', 'rdy']})
    term = float(Q('rdx')) * float(np.abs(ru).max()) * float(np.abs(dnw).max())
    # advance_mu_t's dmdt is m_y times calc_ww_cp's (vertical_mass_flux.esm): dmu_dt_mass, which is dmu_dt at m_y = 1
    asserts = [check(m, 'dmu_dt_mass', 'x,y', S('mut_mudf'), term), check(m, 'ww', 'x,y,ln', S('mut_ww') + Q('ww1'), term)]
    what = ('advance_mu_t: the full mass fluxes it differences, u_2 + (c1h muu + c2h) u_save/msfuy after advance_uv (and '
            'the same for v), and its outputs mudf = dmdt + mu_tend (mu_tend 0; against dmu_dt_mass, advance_mu_t\'s '
            'msftx msfty placement) and ww + ww_save; both bounds are 1e-9 '
            'times the larger of the field\'s max and one summed divergence term, rdx max|ru| max|dnw| (%.3g Pa/s), '
            'since the sums nearly cancel' % term)
    return ov, asserts, what


COMPONENTS = {
    'acoustic_pressure.esm': ('WRFAcousticPressure', pressure, 'ac_prho', ['grav2d_nodamp', 'grav2d', 'qss_periodic', 'qss_open'] + list(TERRAIN) + ['qss_rot']),
    'acoustic_theta.esm': ('WRFAcousticTheta', theta, 'ac_theta', ['grav2d_nodamp', 'qss_periodic', 'qss_open'] + list(TERRAIN) + ['qss_rot']),
    'acoustic_vertical.esm': ('WRFAcousticVertical', vertical, 'ac_w', ['grav2d_nodamp', 'qss_periodic', 'qss_open'] + list(TERRAIN) + ['qss_rot']),
    'horizontal_pressure_gradient.esm': ('WRFHorizontalPressureGradient', momentum, 'ac_uv', ['grav2d_nodamp', 'qss_periodic', 'qss_open'] + list(TERRAIN) + ['qss_rot']),
    'vertical_mass_flux.esm': ('WRFVerticalMassFlux', mass, 'ac_mu', ['grav2d_nodamp', 'qss_periodic', 'qss_open'] + list(TERRAIN) + ['qss_rot']),
    'external_mode_filter.esm': ('WRFExternalModeFilter', filter_em, 'ac_em', ['grav2d', 'qss_periodic_em', 'qss_open_em'] + list(TERRAIN) + ['qss_rot_em'], EM_CALLS),
}
ONLY_CASES = os.environ.get('FILL_CASES', '').split(',') if os.environ.get('FILL_CASES') else None
MSF_ROT = ('The map factors are non-uniform (0.95 to 1.05, conformal), the size of the 36 km CONUS Lambert grid\'s '
           '(data/eqwefic/conus36), so every map-factor term of the routine is exercised.')


def main(only=None):
    for fname, (model, fn, prefix, cases, *calls) in COMPONENTS.items():
        if only and fname not in only:
            continue
        path = os.path.join(COMP, fname)
        doc = json.load(open(path))
        tests = {t['id']: t for t in doc['models'][model].get('tests', [])}
        for case in cases:
            if ONLY_CASES and case not in ONLY_CASES:
                continue
            run, bx, by, cdesc = CASES[case]
            for call in (calls[0] if calls else CALLS):
                if case in TERRAIN and calls and call == 2:
                    continue  # filter_em's call-2 check needs an emdiv = 0 twin run, which the terrain set lacks
                ov, asserts, what = fn(run, call)
                tid = f'{prefix}_{case}_ss{call}'
                tests[tid] = {
                    'id': tid,
                    'description': (f'Reference: WRF 4.8 r8 build (gfortran -fdefault-real-8; '
                                    + ('code/.build-cache/wrf-r8-terrain, ctessum-claude/WRF cf092a53' if case in TERRAIN else
                                       'code/.build-cache/wrf-r8-tendf, ctessum-claude/WRF earthsciml-instrumented 380e4cf8' if case in ROT else
                                       'code/.build-cache/wrf-r8-smallstep, ctessum-claude/WRF earthsciml-instrumented 67de9ffb')
                                    + f'), {cdesc}; {where(call)}; '
                                    f'{what}. Lateral rules injected: grids/wrf_arw_c {bx} along x, {by} along y. '
                                    + (MSF_ROT if case in ROT else 'Every map factor is 1.') +
                                    f' Each assertion is the Linf error over the whole field, bounded by '
                                    f'{REL:g} times the largest |WRF value| of that field. Filled by '
                                    f'tools/fill_wrf_acoustic_tests.py.'),
                    'time_span': {'start': 0.0, 'end': 0.0},
                    'operator_imports': [{'ref': '${ESD_ROOT}/grids/wrf_arw_c/' + r + '.esm',
                                          'bindings': {'NX': NXYL[0], 'NY': NXYL[1], 'NLEV': NXYL[2]}} for r in rules(bx, by)],
                    'parameter_overrides': ov,
                    'assertions': asserts,
                }
        doc['models'][model]['tests'] = list(tests.values())
        with open(path, 'w') as f:
            json.dump(doc, f, indent=1)
            f.write('\n')
        print(fname, len(doc['models'][model]['tests']), 'tests')




# ---------------------------------------------------------------------------------------------------------------
# couplings/eqweather_dry_ideal_split{,_open}.esm: the large-step tendencies of the PROGNOSTIC state at a stage predictor
# ---------------------------------------------------------------------------------------------------------------
def split_state(Q):
    """WRF's predictor y* (ss_prep: u_save, ..., mu_save and the predictor's mut, muu, muv) as the coupled state."""
    c1h, c2h, c1f, c2f = Q('c1h'), Q('c2h'), Q('c1f'), Q('c2f')
    lay = lambda mu: c1h[None, :, None] * mu[:, None, :] + c2h[None, :, None]
    return {'U': lay(Q('muu')) * Q('u_save') / Q('msfuy')[:, None, :],
            'V': lay(Q('muv')) * Q('v_save') * Q('msfvx_inv')[:, None, :],
            'W': (c1f[None, :, None] * Q('mut')[:, None, :] + c2f[None, :, None]) * Q('w_save') / Q('msfty')[:, None, :],
            'Th': lay(Q('mut')) * Q('t_save'), 'ph': Q('ph_save'), 'mu': Q('mu_save')}


SPLIT_CASES = {  # test-id stem: (run, open flag, case description)
    'grav2d_nodamp': ('grav2d_nodiff_nodamp', 0.0, CASES['grav2d_nodamp'][3]),
    'qss_open': ('qss_open_nd', 1.0, 'em_quarter_ss made dry (qv 0 in the sounding; warm bubble in a sheared sounding) with open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, diff_opt 0, damp_opt 0, smdiv 0, emdiv 0'),
    'qss_open_ray': ('qss_open_ray', 1.0, 'em_quarter_ss made dry with open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, diff_opt 0, damp_opt 2 (dampcoef 0.003 1/s, zdamp 5 km), smdiv 0, emdiv 0'),
    'qss_open_diff1': ('qss_open_diff1', 1.0, 'em_quarter_ss made dry with open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, diff_opt 1, km_opt 1 (khdif = kvdif = 500 m2/s), bl_pbl_physics 0, damp_opt 0, smdiv 0, emdiv 0'),
    'qss_open_full': ('qss_open_full', 1.0, 'em_quarter_ss made dry with open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, diff_opt 1, km_opt 1 (khdif = kvdif = 500 m2/s), bl_pbl_physics 0, damp_opt 2 (dampcoef 0.003 1/s, zdamp 5 km), smdiv 0.1, emdiv 0.01 (WRF\'s defaults)'),
    'hill2d_nd': ('hill2d_nd', 1.0, CASES['hill2d'][3].replace(', WRF\'s default acoustic damping', ', with WRF\'s default acoustic damping')),
    'hill3d_nd': ('hill3d_nd', 1.0, CASES['hill3d'][3]),
    'hill2d_full': ('hill2d_full', 1.0, CASES['hill2d'][3].replace('diff_opt 0, damp_opt 0', 'ztop 30 km, diff_opt 1, km_opt 1 (khdif = kvdif = 500 m2/s), bl_pbl_physics 0, damp_opt 2 (dampcoef 0.003 1/s, zdamp 10 km)')),
    'hill3d_full': ('hill3d_full', 1.0, CASES['hill3d'][3].replace('diff_opt 0, damp_opt 0', 'diff_opt 1, km_opt 1 (khdif = kvdif = 500 m2/s), bl_pbl_physics 0, damp_opt 2 (dampcoef 0.003 1/s, zdamp 5 km)')),
}
SPLIT_TERRAIN = ('hill2d_nd', 'hill3d_nd', 'hill2d_full', 'hill3d_full')
HILL2DDESC = (' em_hill2d_x is uniform in y, and v moves only where the diffusion\'s open-y edge rows (left undiffused by '
              'diff_opt 1) make the rows differ, so rv_tend is a small difference of y pressure-gradient terms of the '
              'size of ru_tend\'s; its bound is 1e-9 max|ru_tend|.')
TERRAINDESC = (' TERRAIN: the host\'s ht is WRF\'s, and the initial condition of the ground offset wsd is W*(1) - W_sfc(U*, '
               'V*) at the predictor (terrain_lower_boundary.esm\'s formula applied in the filler to the predictor\'s '
               'coupled momenta, checked bit-exact against WRF\'s set_w_surface and advance_w in that component\'s own '
               'tests), so the host\'s W_eff reproduces WRF\'s ground W at y*. The Rayleigh sounding u_base, v_base, '
               't_base, z_base is the run\'s own (the \'tendf3d\' dump), since over terrain the first column of the '
               'state is not the sounding.')
DIFFDESC = (' WRF\'s tendencies here also hold the diff_opt 1 diffusion, evaluated once per step at RK stage 1 '
            '(rk_tendency\'s forward step) and added to every stage by rk_addtend_dry; it is taken out of the expected '
            'sums using the run\'s \'tendf3d\' dump of step 1 (hdiff_* + vdiff_*; ctessum-claude/WRF 380e4cf8, '
            'code/.build-cache/wrf-r8-tendf), and at stage 1, whose predictor is the state it was evaluated at, the '
            'diffusion component\'s tendencies of U, V, W and Theta are asserted against it, each bounded by 1e-9 '
            'times the largest |value| of the stage tendency it is part of.')
RAYDESC = (' WRF\'s tendencies here also hold the damp_opt 2 Rayleigh terms, evaluated once per step at RK stage 1 '
           '(rk_tendency\'s forward step) and added to every stage by rk_addtend_dry; they are taken out of the expected '
           'sums using the run\'s \'tendf3d\' dump of step 1 (ctessum-claude/WRF 380e4cf8, code/.build-cache/'
           'wrf-r8-tendf), and at stage 1, whose predictor is the state they were evaluated at, the Rayleigh '
           'component\'s tendencies of U, V, W and Theta are asserted against them.')
SPLIT_FILE = {'grav2d_nodamp': 'eqweather_dry_ideal_split.esm', 'qss_open': 'eqweather_dry_ideal_split_open.esm',
              'qss_open_ray': 'eqweather_dry_ideal_split_open.esm', 'qss_open_diff1': 'eqweather_dry_ideal_split_open.esm',
              'qss_open_full': 'eqweather_dry_ideal_split_open.esm',
              **{c: 'eqweather_dry_ideal_split_open.esm' for c in SPLIT_TERRAIN}}
RAY_ON = ('_ray', '_full')  # cases whose run has damp_opt 2
DIFF_ON = ('_diff1', '_full')  # cases whose run has diff_opt 1


def base_sounding(run):
    """WRF's u_base, v_base, t_base, z_base (module_initialize_ideal.F: the first column of the initial state, z the
    layer-mean height), from the stage-1 'ss_prep' dump's time-n state; and dampcoef, zdamp from the namelist. Over
    terrain the first column is not the sounding: there they are read from the run's 'tendf3d' dump."""
    Q = load(run, 'ss_prep', 1)
    if run in SPLIT_TERRAIN:
        T = load_tendf(run, 1)
        return {'u_base': T('u_base'), 'v_base': T('v_base'), 't_base': T('t_base'), 'z_base': T('z_base'),
                'dampcoef': float(T('dampcoef')) if run.endswith('_full') else 0.0, 'zdamp': float(T('zdamp'))}
    phi = Q('phb')[0, :, 0] + Q('ph_1')[0, :, 0]
    nml = open(f'{DATA}/runs/{run}/namelist.input').read()
    import re
    damp = int(re.search(r'^\s*damp_opt\s*=\s*(\d+)', nml, re.M).group(1))
    num = lambda k: float(re.search(rf'^\s*{k}\s*=\s*([-0-9.eE]+)', nml, re.M).group(1))
    return {'u_base': Q('u_1')[0, :, 0], 'v_base': Q('v_1')[0, :, 0], 't_base': Q('t_1')[0, :, 0],
            'z_base': 0.5 * (phi[:-1] + phi[1:]) / float(Q('g')),
            'dampcoef': num('dampcoef') if damp == 2 else 0.0, 'zdamp': num('zdamp')}


def acoustic_namelist(run):
    """smdiv, emdiv and the acoustic substep dts = time_step / time_step_sound of the run's namelist: what the split
    documents' host reads for the divergence damping and the external-mode filter. A test carries them so that a case
    built from it (tools/split_run_case.py) runs the WRF run's damping, and checks dts against the run config."""
    import re
    nml = open(f'{DATA}/runs/{run}/namelist.input').read()
    num = lambda k: float(re.search(rf'^\s*{k}\s*=\s*([-0-9.eE]+)', nml, re.M).group(1))
    return {'smdiv': num('smdiv'), 'emdiv': num('emdiv'), 'dts': num('time_step') / num('time_step_sound')}


def w_sfc_kinematic(Q, U, V):
    """WRF's kinematic ground value of the momenta U (NX+1, k, NY), V (NX, k, NY+1) on OPEN x and y: msftx/2 rdx sum
    over the two u faces of (ht(i) - ht(i-1)) times the cf1..cf3 extrapolation of U to the ground, 0 at an edge face,
    and the same along y (set_w_surface; advance_w's W''(1)). Only for the terrain split tests' wsd."""
    cf = (Q('cf1'), Q('cf2'), Q('cf3'))
    ht = Q('ht')
    ug = cf[0] * U[:, 0, :] + cf[1] * U[:, 1, :] + cf[2] * U[:, 2, :]
    vg = cf[0] * V[:, 0, :] + cf[1] * V[:, 1, :] + cf[2] * V[:, 2, :]
    nx, ny = ht.shape
    dx = np.zeros((nx + 1, ny))
    dx[1:nx] = ht[1:] - ht[:-1]
    dy = np.zeros((nx, ny + 1))
    dy[:, 1:ny] = ht[:, 1:] - ht[:, :-1]
    return (Q('msftx') * 0.5 * float(Q('rdx')) * (dx[1:] * ug[1:] + dx[:-1] * ug[:-1])
            + Q('msfty') * 0.5 * float(Q('rdy')) * (dy[:, 1:] * vg[:, 1:] + dy[:, :-1] * vg[:, :-1]))


def load_tendf(run, call):
    return load(run, 'tendf3d', call)


def split_test(case, stage, moist=False, t_forcing=None):
    """stage: the ss_prep dump call, 3 per step (1-3 are the RK stages of step 1).
    t_forcing: a part of WRF's t_tend the document does not carry (the WSM6 document's h_diabatic feedback), taken out
    of the expected sum.
    moist: the moist documents (couplings/eqweather_moist_ideal_split_open.esm), whose host takes cqu, cqv and
    cqw from the moisture coefficients of the predictor's qv: no cq overrides, and the coupled qv as a state."""
    run, opn, cdesc = SPLIT_CASES[case]
    Q = load(run, 'ss_prep', stage)
    H = 'EqWeatherDryIdealSplit'
    dnw = np.asarray(Q('dnw'))
    ic = {f'{H}.{k}': jl(v) for k, v in split_state(Q).items()}
    ov = {f'{H}.{k}': jl(Q(k)) for k in ['mub', 'phb', 'alb', 'pb'] + ([] if moist else ['cqu', 'cqv']) +
          ['c1h', 'c2h', 'c1f', 'c2f', 'rdnw', 'dnw', 'rdn', 'fnm', 'fnp', 'msftx', 'msfty', 'msfux', 'msfuy', 'msfvx',
           'msfvy']}
    ov.update({f'{H}.{k}': float(Q(k)) for k in ['rdx', 'rdy', 'cf1', 'cf2', 'cf3']})
    ov[f'{H}.znw'] = np.concatenate([[1.0], 1.0 + np.cumsum(dnw)]).tolist()
    # cqw is the mixing ratio q on the interfaces as pg_buoy_w reads it (0 dry); ss_prep holds 1/(1 + q), written over it
    if moist:  # the predictor's qv (moist at the stage's start), coupled with the predictor's column mass
        M = load(run, 'moist_upd', stage)
        lay = Q('c1h')[None, :, None] * Q('mut')[:, None, :] + Q('c2h')[None, :, None]
        ic['EqWeatherMoistScalars.Q_qv'] = jl(lay * M('q_star_qv'))
    else:
        assert np.all(Q('cqw')[:, 1:-1, :] == 1.0), run  # 1 inside the column; WRF leaves the two ends unset (0)
        ov[f'{H}.cqw'] = np.zeros_like(Q('cqw')).transpose(0, 2, 1).tolist()
    # the lid extrapolation weights (start_em.F): cfn = (dnw/2 + dn)/dn, cfn1 = -dnw/2/dn at the top layer
    dn_top = 1.0 / float(Q('rdn')[-2])
    ov[f'{H}.cfn'] = (0.5 * dnw[-1] + dn_top) / dn_top
    ov[f'{H}.cfn1'] = -0.5 * dnw[-1] / dn_top
    nx, ny = Q('mub').shape
    ov.update({f'{H}.f': np.zeros((nx, ny)).tolist(), f'{H}.e': np.zeros((nx, ny)).tolist(),
               f'{H}.sina': np.zeros((nx, ny)).tolist(), f'{H}.cosa': np.ones((nx, ny)).tolist()})
    ov.update({f'{H}.{k}': opn for k in ['open_xs', 'open_xe', 'open_ys', 'open_ye']})
    ov.update({f'{H}.{k}': v for k, v in acoustic_namelist(run).items()})
    if opn:  # the open cases set the Rayleigh sounding; the periodic em_grav2d_x tests leave Ray at its defaults (off)
        ov.update({f'{H}.{k}': (v.tolist() if hasattr(v, 'tolist') else v) for k, v in base_sounding(run).items()})
    if case in SPLIT_TERRAIN:
        st = split_state(Q)
        ov[f'{H}.ht'] = jl(Q('ht'))
        ic[f'{H}.wsd'] = jl(st['W'][:, 0, :] - w_sfc_kinematic(Q, st['U'], st['V']))
    hyd = float(Q('g')) * float(np.abs(Q('mut')).max())  # size of the hydrostatic terms that cancel in rw_tend
    c1f, c2f, msfty, mut = Q('c1f'), Q('c2f'), Q('msfty'), Q('mut')
    ru, rv, rw, tt = Q('ru_tend'), Q('rv_tend'), Q('rw_tend'), Q('t_tend')
    ray = []
    if case.endswith(RAY_ON):
        # rk_addtend_dry added the stage-1 Rayleigh terms (tendf3d call 1) to every stage's tendency: take them out of
        # WRF's sums, and at stage 1, where the frozen terms were evaluated at this very state, check them too
        T = load_tendf(run, (stage - 1) // 3 + 1)  # the frozen terms of the stage's own step
        msfuy, msfvx, msfty = Q('msfuy'), Q('msfvx'), Q('msfty')
        dU, dV, dW = T('ray_u') / msfuy[:, None, :], T('ray_v') / msfvx[:, None, :], T('ray_w') / msfty[:, None, :]
        ru, rv, rw, tt = ru - dU, rv - dV, rw - dW, tt - T('ray_t') / msfty[:, None, :]
        if (stage - 1) % 3 == 0:
            ray = [check('Ray', 'dU_ray', 'xs,y,l', dU, 0.0), check('Ray', 'dV_ray', 'x,ys,l', dV, 0.0),
                   check('Ray', 'dW_ray', 'x,y,ln', dW, 0.0), check('Ray', 'dTh_ray', 'x,y,l', T('ray_t'), 0.0)]
    dif = []
    if case.endswith(DIFF_ON):
        # the same for the diff_opt 1 diffusion: hdiff_* + vdiff_* of step 1, divided by the map factor as
        # rk_addtend_dry adds them; the component reads t_init, the K fields and kvdif, which the host carries
        T = load_tendf(run, (stage - 1) // 3 + 1)  # the frozen terms of the stage's own step
        msfuy, msfvx, msfty = Q('msfuy'), Q('msfvx'), Q('msfty')
        sz = {k: float(np.abs(a).max()) for k, a in (('u', ru), ('v', rv), ('w', rw), ('t', tt))}
        dU = (T('hdiff_u') + T('vdiff_u')) / msfuy[:, None, :]
        dV = (T('hdiff_v') + T('vdiff_v')) / msfvx[:, None, :]
        dW = (T('hdiff_w') + T('vdiff_w')) / msfty[:, None, :]
        dT = T('hdiff_t') + T('vdiff_t')
        ru, rv, rw, tt = ru - dU, rv - dV, rw - dW, tt - dT / msfty[:, None, :]
        ov.update({f'{H}.{k}': jl(T(k)) for k in ['t_init', 'xkmhd', 'xkhh']})
        ov[f'{H}.kvdif'] = float(T('kvdif'))
        if (stage - 1) % 3 == 0:
            dif = [check('Diff', 'dU_diff', 'xs,y,l', dU, sz['u']), check('Diff', 'dV_diff', 'x,ys,l', dV, sz['v']),
                   check('Diff', 'dW_diff', 'x,y,ln', dW, sz['w']), check('Diff', 'dTh_diff', 'x,y,l', dT, sz['t'])]
    if t_forcing is not None:
        tt = tt - t_forcing
    # em_hill2d_x is uniform in y, and v stays 0 unless the diffusion's open-y edge rows (which diff_opt 1 leaves
    # undiffused) make the rows differ: then rv_tend is a small difference of y pressure-gradient terms of the size of
    # ru_tend's, and is resolved only to round-off of those (bound 1e-9 max|ru_tend|)
    rv_floor = float(np.abs(ru).max()) if case.startswith('hill2d') else 0.0
    asserts = [check(H, 'ru_tend_dyn', 'xs,y,l', ru, 0.0), check(H, 'rv_tend_dyn', 'x,ys,l', rv, rv_floor),
               check(H, 'rw_tend_dyn', 'x,y,ln', rw, hyd), check(H, 't_tend_dyn', 'x,y,l', tt, 0.0),
               check(H, 'ph_tend_dyn', 'x,y,ln', Q('ph_tend'), 0.0)] + ray + dif
    tid = f'split_{case}_stage{stage}'
    tendf_run = case.endswith(RAY_ON + DIFF_ON)
    if case in SPLIT_TERRAIN:
        tendf_run = True  # the terrain runs are of the tendf build (alone is then decided by the diffusion below)
    build = ('code/.build-cache/wrf-r8-terrain, ctessum-claude/WRF earthsciml-instrumented cf092a53 (380e4cf8 plus '
             'the ESM_IDEAL_HILL initialisation)' if case in SPLIT_TERRAIN else
             'code/.build-cache/wrf-r8-tendf, ctessum-claude/WRF earthsciml-instrumented 380e4cf8' if tendf_run else
             'code/.build-cache/wrf-r8-smallstep, ctessum-claude/WRF earthsciml-instrumented 67de9ffb')
    alone = '' if case.endswith(RAY_ON + DIFF_ON) else ' (no diffusion in this run, so they are rk_tendency\'s alone)'
    return {'id': tid,
            'description': (f'Reference: WRF 4.8 r8 build ({build}), {cdesc}; the \'ss_prep\' dump of RK '
                            f'stage {(stage - 1) % 3 + 1} of step {(stage - 1) // 3 + 1}. Initial state: the stage predictor y* (u_save, v_save, w_save, '
                            f't_save, ph_save, mu_save) coupled with the predictor\'s column masses (muu, muv, mut) into '
                            f'U, V, W, Theta, phi\', mu\'; expected: the stage\'s large-step tendencies ru_tend, rv_tend, '
                            f'rw_tend, t_tend and ph_tend, which WRF adds in every acoustic substep{alone}. This tests the diagnosis of u, v, w, theta\', the '
                            f'column masses and the mass fluxes from the prognostic state against the arrays WRF itself '
                            f'computed.{RAYDESC if case.endswith(RAY_ON) else ""}{DIFFDESC if case.endswith(DIFF_ON) else ""} rw_tend is hydrostatically balanced to ~1e-9 of terms of size g mu_t, so its bound '
                            f'is 1e-9 g max|mu_t| ({1e-9 * hyd:.3g}). The acoustic parts are 0 at y = y*.{TERRAINDESC if case in SPLIT_TERRAIN else ""}{HILL2DDESC if case.startswith("hill2d") else ""} Filled by '
                            f'tools/fill_wrf_acoustic_tests.py.'),
            'time_span': {'start': 0.0, 'end': 0.0},
            'initial_conditions': ic, 'parameter_overrides': ov, 'assertions': asserts}


def main_split(cases=('grav2d_nodamp',)):
    fname = SPLIT_FILE[cases[0]]
    path = os.path.join(HERE, '..', 'couplings', fname)
    doc = json.load(open(path))
    m = doc['models']['SplitTests']  # the test carrier: the host is mounted by reference, which drops its tests
    tests = {t['id']: t for t in m.get('tests', [])}
    for case in cases:
        for stage in (1, 2, 3):
            t = split_test(case, stage)
            tests[t['id']] = t
    m['tests'] = list(tests.values())
    with open(path, 'w') as f:
        json.dump(doc, f, indent=1)
        f.write('\n')
    print(fname, len(m['tests']), 'tests')


if __name__ == '__main__':
    if sys.argv[2:] == ['split']:
        main_split()
    elif sys.argv[2:] == ['split_open']:
        main_split(('qss_open', 'qss_open_ray', 'qss_open_diff1', 'qss_open_full'))
    elif sys.argv[2:] == ['split_terrain']:
        main_split(SPLIT_TERRAIN)
    else:
        main(sys.argv[2:] or None)
