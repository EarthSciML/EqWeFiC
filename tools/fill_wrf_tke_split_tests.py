#!/usr/bin/env python3
"""Fill the SplitTests of couplings/eqweather_wsm6_tke_ideal_split_open.esm (WSM6 + the diff_opt 2 / km_opt 2 TKE
closure) from r8 WRF dumps, and write the start of an end-to-end case.

usage: fill_wrf_tke_split_tests.py [<data-dir>] [--e2e OUT.json]

<data-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_tke. Its runs/tke_mp6_e2e_consist
holds every ss_prep, ss_finish, moist_upd, mp3d, mp3d_out and tke3d dump of a 60-step em_quarter_ss run with WSM6,
diff_opt 2, km_opt 2 (ctessum-claude/WRF earthsciml-instrumented 6c8bbd32, the N130/B42-consistent build).

Each test starts the document from WRF's state at RK stage 1 of a big step (the host state, base state and geometry
as tools/fill_wrf_acoustic_tests.py writes them for the split documents, the coupled moisture of moist_upd and the
coupled TKE from tke3d_km's tke_2) and asserts, at t = 0, what first_rk_step_part2 computes from that state: the
deformation, N^2, the four eddy viscosities, the TKE budget, the stress diffusion of U, V, W and the diffusion of
theta_m, the TKE and the six WSM6 species. The assertions are Linf over each whole field at 1e-9 of the field's
largest |WRF value| (rel 0), as in the components' own tests (tools/fill_wrf_tke_tests.py); here the inputs are not
WRF's arrays but what the document derives from the state (phy_prep's column through WRFColumnGeometry, the uncoupled
winds and moisture, the column mass), so the tests check the wiring and the derivations. --e2e writes the step-1 test
alone, for tools/split_run_case.py --tests. This only extracts numbers.
"""
import json
import os
import sys

import numpy as np

DATA = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else \
    '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_tke'
E2E = sys.argv[sys.argv.index('--e2e') + 1] if '--e2e' in sys.argv else None
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0], DATA]  # the fill modules read their data directory from argv[1] at import
sys.path.insert(0, HERE)
import fill_wrf_acoustic_tests as fa  # noqa: E402
import fill_wrf_tke_tests as ft  # noqa: E402

RUN = 'tke_mp6_e2e_consist'
DOC = os.path.join(HERE, '..', 'couplings', 'eqweather_wsm6_tke_ideal_split_open.esm')
STEPS = [30, 60]
SPECIES = ['qv', 'qc', 'qr', 'qi', 'qs', 'qg']
H, M = 'EqWeatherDryIdealSplit', 'EqWeatherMoistScalars'


def start_state(step):
    """the document's initial state at RK stage 1 of `step` (ss_prep call 3 step - 2)"""
    stage = 3 * step - 2
    fa.SPLIT_CASES[RUN] = (RUN, 1.0, RUN)
    t = fa.split_test(RUN, stage, moist=True)
    P, Mu = fa.load(RUN, 'ss_prep', stage), fa.load(RUN, 'moist_upd', stage)
    lay = P('c1h')[None, :, None] * P('mut')[:, None, :] + P('c2h')[None, :, None]
    for sp in SPECIES:
        t['initial_conditions'][f'{M}.Q_{sp}'] = ft.jl(lay * Mu(f'q_star_{sp}'))
    K = ft.load(RUN, 'tke3d_km', step)
    t['initial_conditions']['Tke.Q_tke'] = ft.jl(lay * ft.trim(K('tke_2'), 't'))
    t0, rvovrd = 300.0, 461.6 / 287.0
    t['parameter_overrides'][f'{H}.t_base'] = ((P('t_1')[0, :, 0] + t0) / (1.0 + rvovrd * Mu('q_star_qv')[0, :, 0])
                                               - t0).tolist()
    for k in ('xkmhd', 'xkhh'):  # the constant-K diffusion is mounted but off (diff_opt 2)
        t['parameter_overrides'][f'{H}.{k}'] = np.zeros_like(np.asarray(t['parameter_overrides'].get(
            f'{H}.{k}', np.zeros((ft.NX, ft.NY, ft.NL))))).tolist()
    t['parameter_overrides'][f'{H}.kvdif'] = 0.0
    return t


def check(model, var, s, ref, floor):
    return ft.check(model, var, s, ref, floor)


def asserts(step):
    K, R, Dd = ft.load(RUN, 'tke3d_km', step), ft.load(RUN, 'tke3d_rhs', step), ft.load(RUN, 'tke3d_diff', step)
    I = ft.load(RUN, 'tke3d_in', step)
    rmax = lambda name, key, s, edge0=False: ft.run_max(RUN, STEPS, name, key, s, edge0)  # noqa: E731
    out = []
    for var, key, s in [('D11', 'defor11', 't'), ('D22', 'defor22', 't'), ('D33', 'defor33', 't'),
                        ('D12', 'defor12', 'e'), ('D13', 'defor13', 'uw'), ('D23', 'defor23', 'vw')]:
        out.append(check('Def', var, s, ft.ring0(ft.trim(K(key), s), s), rmax('tke3d_km', key, s, True)))
    out.append(check('N2', 'bn2', 't', ft.trim(K('bn2'), 't'), rmax('tke3d_km', 'bn2', 't')))
    for k in ('xkmh', 'xkmv', 'xkhh', 'xkhv'):
        out.append(check('Km', k, 't', ft.trim(K(k), 't'), rmax('tke3d_km', k, 't')))
    tend = R('tke_tend_out') - R('tke_tend_in')
    tmax = max(float(np.abs(ft.load(RUN, 'tke3d_rhs', c)('tke_tend_out') - ft.load(RUN, 'tke3d_rhs', c)('tke_tend_in')).max())
               for c in STEPS)
    out.append(check('Bud', 'tke_tend', 't', tend, tmax))
    for var, h, v, s in [('hdiff_u', 'h_ru', None, 'u'), ('hdiff_v', 'h_rv', None, 'v'), ('hdiff_w', 'h_rw', None, 'w'),
                         ('vdiff_u', 'v_ru', None, 'u'), ('vdiff_v', 'v_rv', None, 'v'), ('vdiff_w', 'v_rw', None, 'w')]:
        out.append(check('Sd', var, s, ft.trim(Dd(h), s), rmax('tke3d_diff', h, s)))
    names = {2: 'qv', 3: 'qc', 4: 'qr', 5: 'qi', 6: 'qs', 7: 'qg'}
    items = [('Sth', 'h_t', 'v_t'), ('Ste', 'h_tke', 'v_tke')]
    items += [(f'S{names[im]}', f'h_moist_{im}', f'v_moist_{im}') for im in range(2, int(I('num_moist')) + 1)]
    for comp, hk, vk in items:
        out.append(check(comp, 'hdiff', 't', ft.trim(Dd(hk), 't'), rmax('tke3d_diff', hk, 't')))
        out.append(check(comp, 'vdiff', 't', ft.trim(Dd(vk), 't'), rmax('tke3d_diff', vk, 't')))
    return out


def main():
    if E2E:
        t = start_state(1)
        t['id'] = f'e2e_{RUN}'
        t['assertions'] = []
        json.dump([t], open(E2E, 'w'))
        print('wrote', E2E)
        return
    doc = json.load(open(DOC))
    tm = doc['models']['SplitTests']
    tests = []
    for step in STEPS:
        t = start_state(step)
        t['id'] = f'tke_{RUN}_step{step}'
        t['time_span'] = {'start': 0.0, 'end': 0.0}
        t['assertions'] = asserts(step)
        t['description'] = (
            f'Reference: {ft.BUILD}, {RUN} (em_quarter_ss with WSM6, flat, open x and y, NX 10, NY 9, NLEV 8, dx 2 km, '
            f'dt 12 s, diff_opt 2, km_opt 2, tke_adv_opt 1, damp_opt 2, no surface layer); big step {step}: the '
            f'document started from WRF\'s state at RK stage 1 (ss_prep {3 * step - 2}, moist_upd {3 * step - 2}, '
            f'tke3d_km {step} tke_2), asserting at t = 0 the closure first_rk_step_part2 computes from it (tke3d_km, '
            f'tke3d_rhs, tke3d_diff {step}): the deformation (edge ring zeroed), N^2, xkmh, xkmv, xkhh, xkhv, the TKE '
            f'budget\'s tke_tend, the stress diffusion of u, v, w and the horizontal and vertical diffusion of theta_m, '
            f'the TKE and the six WSM6 species. Every closure input is derived inside the document (phy_prep through '
            f'WRFColumnGeometry, the uncoupled winds and moisture, the TKE from the coupled state). Each assertion is the '
            f'Linf error over the whole field at 1e-9 of the field\'s largest |WRF value| over steps {STEPS} (rel 0). '
            f'Filled by tools/fill_wrf_tke_split_tests.py.')
        tests.append(t)
    tm['tests'] = tests
    with open(DOC, 'w') as f:
        json.dump(doc, f, indent=1)
        f.write('\n')
    print(len(tests), 'tests', sum(len(t['assertions']) for t in tests), 'assertions')


if __name__ == '__main__':
    main()
