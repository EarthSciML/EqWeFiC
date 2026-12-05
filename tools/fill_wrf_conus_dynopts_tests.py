#!/usr/bin/env python3
"""Fill the real-data (36 km CONUS) inline tests of three wrf_arw_3d leaves from r8 WRF dumps.

usage: fill_wrf_conus_dynopts_tests.py [<data-dir>]

<data-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/conus_dynopts. Its runs/a and runs/b
are the conus36 dynamics-only case (consist_r8_1core_dynonly_diff1 inputs) run for 9 minutes by the
ctessum-claude/WRF fork at d6058d2d (code/.build-cache/wrf-r8-real-dynopts-consist; see
data/eqwefic/notes/conus_dynopts.md):
  runs/a  ESM_DUMP=p_rho_phi,damp3: calc_p_rho_phi with hypsometric_opt 2, and advance_w's damp_opt 3 update
  runs/b  as a with zadvect_implicit 1, w_crit_cfl 0.05 and ESM_DUMP=dyn3d, so that w_damp acts somewhere
This only extracts numbers: every test is a small horizontal window of the 125 x 85 x 40 domain, and the
components' equations are hand-written. Tests are replaced by id.

  equation_of_state.esm (WRFEquationOfState, defaults NX 10, NY 9, NLEV 8): both al and p are local to one layer
    (al(k) reads the interfaces k, k+1 and the layer k), so a 10 x 9 window of 8 contiguous layers of the 40 is a
    complete input. eos_conus36_*.
  implicit_w_damping.esm (WRFImplicitWDamping, defaults NX 4, NY 3, NLEV 40): whole columns, since the damping
    depth is measured from the column top. dw_damp at w_pp = w_post is asserted against (w_post - w_pre)/dts.
  w_damping.esm (WRFVerticalVelocityDamping, defaults NX 4, NY 3, NLEV 40): whole columns.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fill_wrf_arw_3d_tests import REL, check, jl, rules  # noqa: E402

DATA = sys.argv[1] if len(sys.argv) > 1 else '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/conus_dynopts'
HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.join(HERE, '..', 'components', 'atmospheric_dynamics', 'wrf_arw_3d')
BUILD = ('WRF 4.8 r8 build (gfortran -fdefault-real-8, the N130-consistent serial em_real build; '
         'code/.build-cache/wrf-r8-real-dynopts-consist, ctessum-claude/WRF d6058d2d)')
CASE = ('the 36 km CONUS dynamics-only case (data/eqwefic/conus36, consist_r8_1core_dynonly_diff1 inputs: Lambert '
        'conformal, e_we 126, e_sn 86, e_vert 41, dx 36 km, dt 180 s, p_top 5000 Pa, hybrid_opt 2, hypsometric_opt 2, '
        'damp_opt 3 with zdamp 5000 m and dampcoef 0.2, w_damping 1, epssm 0.1, all physics off)')
CALL_EOS = {2: 'RK stage 2 of step 1', 6: 'RK stage 3 of step 2'}
CALL_DYN = {4: 'RK stage 1 of step 2', 7: 'RK stage 1 of step 3'}


def load(run, name, call):
    v = json.load(open(f'{DATA}/runs/{run}/dumps/esm_dump_{name}_{call}.json'))['vars']

    def A(k):
        x = v[k]
        a = np.array(x['data'], dtype=float)
        return a.reshape(x['shape'], order='F') if x['shape'] else a.ravel()[0]
    return A


def win(a, i0, j0, nx, ny, k0=None, nk=None):
    """Window (i0:i0+nx, j0:j0+ny) of a Fortran (i, k, j) or (i, j) field, 0-based, optionally levels k0:k0+nk."""
    a = np.asarray(a)
    if a.ndim == 2:
        return a[i0:i0 + nx, j0:j0 + ny]
    a = a[i0:i0 + nx, :, j0:j0 + ny]
    return a if k0 is None else a[:, k0:k0 + nk, :]


def where(i0, j0, nx, ny):
    return f'WRF i {i0 + 1}..{i0 + nx}, j {j0 + 1}..{j0 + ny}'


# ---------------------------------------------------------------- equation of state, hypsometric_opt 2
EOS = 'WRFEquationOfState'
EOS_WINDOWS = {  # name: (i0, j0, k0, what)
    'rockies_low': (37, 41, 0, 'over the Rocky Mountains, where the column mass is smallest (muts 63 kPa), lowest 8 '
                    'layers'),
    'rockies_top': (37, 41, 32, 'over the Rocky Mountains, top 8 layers (the hybrid coordinate is pure pressure '
                    'there: c3 = 0)'),
    'plains_mid': (70, 30, 16, 'over the southern Great Plains, layers 17 to 24'),
}


def eos_test(name, call):
    i0, j0, k0, what = EOS_WINDOWS[name]
    P = load('a', 'p_rho_phi', call)
    nx, ny, nk = 10, 9, 8
    W = lambda k, nn=nk: win(P(k), i0, j0, nx, ny, k0, nn)  # noqa: E731
    ov = {f'{EOS}.ph': jl(W('ph', nk + 1)), f'{EOS}.phb': jl(W('phb', nk + 1)), f'{EOS}.alb': jl(W('alb')),
          f'{EOS}.pb': jl(W('pb')), f'{EOS}.theta_p': jl(W('t')), f'{EOS}.mu': jl(win(P('mu'), i0, j0, nx, ny)),
          f'{EOS}.muts': jl(win(P('muts'), i0, j0, nx, ny))}
    for k in ('c1h', 'c2h', 'c3h', 'c4h', 'rdnw'):
        ov[f'{EOS}.{k}'] = np.asarray(P(k))[k0:k0 + nk].tolist()
    for k in ('c3f', 'c4f'):
        ov[f'{EOS}.{k}'] = np.asarray(P(k))[k0:k0 + nk + 1].tolist()
    ov[f'{EOS}.ptop'] = float(P('p_top'))
    ov[f'{EOS}.hypsometric_opt'] = 2
    assert int(P('hypsometric_opt')) == 2 and int(P('use_theta_m')) == 1
    asserts = [check(EOS, 'al', 'x,y,l', W('al'), 0.0), check(EOS, 'p', 'x,y,l', W('p'), 0.0)]
    desc = (f'Reference: {BUILD}, {CASE}; run data/eqwefic/conus_dynopts/runs/a, the \'p_rho_phi\' dump {call} '
            f'({CALL_EOS[call]}) of calc_p_rho_phi (solve_em, after the acoustic steps): its inputs ph_2, phb, alb, pb, '
            f't_2, mu_2, muts, c1h..c4h, c3f, c4f, p_top, and its outputs al and p, on the window {where(i0, j0, nx, ny)}, '
            f'layers {k0 + 1}..{k0 + nk} (interfaces {k0 + 1}..{k0 + nk + 1}), {what}. HYPSOMETRIC_OPT = 2: al from the '
            f'log-pressure form. Both outputs are local to a layer, so the slice of 8 layers is a complete input. '
            f'use_theta_m = 1 with qv > 0, so t_2 is the moist potential-temperature perturbation and WRF\'s moist '
            f'equation of state reduces to the dry form written here. The map factors (0.97 to 1.04) do not enter. '
            f'Each assertion is the Linf error over the window, bounded by {REL:g} times its largest |WRF value|. '
            f'Lateral rules injected: grids/wrf_arw_c open along x and y (only wrf_diff_lev acts). Filled by '
            f'tools/fill_wrf_conus_dynopts_tests.py.')
    return {'id': f'eos_conus36_{name}_call{call}', 'description': desc, 'time_span': {'start': 0.0, 'end': 0.0},
            'operator_imports': [{'ref': '${ESD_ROOT}/grids/wrf_arw_c/' + r + '.esm',
                                  'bindings': {'NX': nx, 'NY': ny, 'NLEV': nk}} for r in rules('open', 'open')],
            'parameter_overrides': ov, 'assertions': asserts}


# ---------------------------------------------------------------- damp_opt 3
DAMP = 'WRFImplicitWDamping'
NXW, NYW = 4, 3
DAMP_WINDOWS = {  # name: (i0, j0, what)
    'msf_high': (1, 1, 'the south-west corner of the interior, where m_y is largest (1.04)'),
    'msf_low': (27, 65, 'between the standard parallels, where m_y is smallest (0.966)'),
}
# advance_w runs 1 + 2 + 4 times per step (RK stage 1: one substep of dt/3; stages 2, 3: dts = dt/4 = 45 s), and
# the dump counter counts every call
DAMP_CALLS = {6: 'step 1, RK stage 3, acoustic substep 3', 10: 'step 2, RK stage 2, acoustic substep 2',
              20: 'step 3, RK stage 3, acoustic substep 3'}


def damp_test(name, call):
    i0, j0, what = DAMP_WINDOWS[name]
    D = load('a', 'damp3', call)
    assert i0 >= int(D('i_start')) - 1 and i0 + NXW <= int(D('i_end'))
    assert j0 >= int(D('j_start')) - 1 and j0 + NYW <= int(D('j_end'))
    W = lambda k: win(D(k), i0, j0, NXW, NYW)  # noqa: E731
    dts = float(D('dts'))
    # the leaf takes the coupled predictor W* = (c1f mu* + c2f) w*/m_y (the split documents' AcState.W_s), formed here
    # with advance_w's own mut, so that m_y W* is exactly the M w_save WRF's update reads
    w_star = ((np.asarray(D('c1f'))[None, :, None] * W('mut')[:, None, :] + np.asarray(D('c2f'))[None, :, None])
              * W('w_save') / W('msfty')[:, None, :])
    ov = {f'{DAMP}.w_pp': jl(W('w_post')), f'{DAMP}.W_s': jl(w_star), f'{DAMP}.ph_s': jl(W('ph_1')),
          f'{DAMP}.phb': jl(W('phb')), f'{DAMP}.msfty': jl(W('msfty')), f'{DAMP}.dampcoef': float(D('dampcoef')),
          f'{DAMP}.zdamp': float(D('zdamp'))}
    rate = (W('w_post') - W('w_pre')) / dts
    asserts = [check(DAMP, 'dw_damp', 'x,y,ln', rate, 0.0)]
    desc = (f'Reference: {BUILD}, {CASE}; run data/eqwefic/conus_dynopts/runs/a, the \'damp3\' dump {call} '
            f'({DAMP_CALLS[call]}: the counter counts every advance_w call) of advance_w (module_small_step_em.F), on the window {where(i0, j0, NXW, NYW)}, '
            f'{what}, whole columns. The dump holds W\'\' after the vertically implicit solve and before the damping '
            f'(w_pre) and after it (w_post), with w_save, ph_1, phb, mut, msfty, c1f, c2f, dts = {dts:g} s; W_s is '
            f'(c1f mut + c2f) w_save/msfty. WRF\'s update '
            f'w_post = (w_pre - dampwt M w_save)/(1 + dampwt), dampwt = dts gamma, is exactly a backward-Euler step of '
            f'dw_damp, so dw_damp evaluated at w_pp = w_post must equal (w_post - w_pre)/dts, which is what is asserted. '
            f'dts gamma reaches 9 at the lid, which is why a consumer must apply it implicitly. damp3_msf_bug = 1 '
            f'(WRF as written, FORTRAN_BUGS B47); m_y is far from 1 here, so the bug-free form would fail. The assertion '
            f'is the Linf error over the window, bounded by {REL:g} times its largest |value|. Filled by '
            f'tools/fill_wrf_conus_dynopts_tests.py.')
    return {'id': f'damp3_conus36_{name}_call{call}', 'description': desc, 'time_span': {'start': 0.0, 'end': 0.0},
            'parameter_overrides': ov, 'assertions': asserts}


# ---------------------------------------------------------------- w_damping
WD = 'WRFVerticalVelocityDamping'


def wd_windows():
    """The two 4 x 3 windows where w_damp acts at the most points, at least 10 cells apart (call 4)."""
    D = load('b', 'dyn3d', 4)
    cnt = (np.asarray(D('drw_wdamp3d')) != 0).sum(axis=1)
    ni, nj = cnt.shape
    cand = sorted(((cnt[i:i + NXW, j:j + NYW].sum(), i, j) for i in range(ni - NXW + 1) for j in range(nj - NYW + 1)),
                  reverse=True)
    first = cand[0]
    second = next(c for c in cand if max(abs(c[1] - first[1]), abs(c[2] - first[2])) >= 10)
    return {'active_a': first[1:], 'active_b': second[1:]}


def wd_test(name, origin, call):
    i0, j0 = origin
    D = load('b', 'dyn3d', call)
    W = lambda k: win(D(k), i0, j0, NXW, NYW)  # noqa: E731
    ov = {f'{WD}.w': jl(W('w_wdamp')), f'{WD}.ww': jl(W('ww_wdamp')), f'{WD}.mut': jl(W('mut_wdamp')),
          f'{WD}.c1f': jl(D('c1f')), f'{WD}.c2f': jl(D('c2f')), f'{WD}.rdnw': jl(D('rdnw')), f'{WD}.dt': float(D('dt')),
          f'{WD}.w_damping': int(D('w_damping')), f'{WD}.zadvect_implicit': int(D('zadvect_implicit')),
          f'{WD}.w_crit_cfl': float(D('w_crit_cfl'))}
    ref = W('drw_wdamp3d')
    n_on = int((ref != 0).sum())
    asserts = [check(WD, 'drw_wdamp', 'x,y,ln', ref, 0.0)]
    desc = (f'Reference: {BUILD}, {CASE}, with zadvect_implicit = 1 and w_crit_cfl = 0.05 (run '
            f'data/eqwefic/conus_dynopts/runs/b) so that the damping acts: at the default threshold of 1 nothing in the '
            f'first steps of this case comes near it (max vertical Courant number 0.30). The \'dyn3d\' dump {call} '
            f'({CALL_DYN[call]}) of rk_tendency: rw_tend after minus before w_damp (drw_wdamp3d), with its inputs w, ww, '
            f'mut, c1f, c2f, rdnw and dt = {float(D("dt")):g} s, on the window {where(i0, j0, NXW, NYW)}, whole columns, '
            f'where the term is non-zero at {n_on} of {ref.size} interfaces. The assertion is the Linf error over the '
            f'window, bounded by {REL:g} times its largest |WRF value|. Filled by tools/fill_wrf_conus_dynopts_tests.py.')
    return {'id': f'wdamp_conus36_{name}_call{call}', 'description': desc, 'time_span': {'start': 0.0, 'end': 0.0},
            'parameter_overrides': ov, 'assertions': asserts}


def write(fname, model, new):
    path = os.path.join(COMP, fname)
    doc = json.load(open(path))
    m = doc['models'][model]
    tests = {t['id']: t for t in m.get('tests', [])}
    for t in new:
        tests[t['id']] = t
    m['tests'] = list(tests.values())
    with open(path, 'w') as f:
        json.dump(doc, f, indent=1)
        f.write('\n')
    print(path, len(m['tests']), 'tests')


def main():
    write('equation_of_state.esm', EOS, [eos_test(n, c) for n in EOS_WINDOWS for c in CALL_EOS])
    write('implicit_w_damping.esm', DAMP, [damp_test(n, c) for n in DAMP_WINDOWS for c in DAMP_CALLS])
    write('w_damping.esm', WD, [wd_test(n, o, c) for n, o in wd_windows().items() for c in CALL_DYN])


if __name__ == '__main__':
    main()
