#!/usr/bin/env python3
"""Write couplings/gwdo_conus36_window.esm: GWDO lifted over [x, y] and wired by couplings/lib/eqweather_3d_gwdo_coupling.esm
on two 8 x 6 x 40 windows of the coarse-CONUS stage S5a reference (conus36/wrf/c2ref_gwd_steps), checked against WRF's
own DTAUX3D and DTAUY3D of big step 1.

usage: mk_gwdo_window_test.py [<wrf run dir>]

The inputs are the PBL driver's time-n column at step 1, rebuilt from history frame 0 as phy_prep forms it
(first_rk_step_part1 hands GWDO P_PHY = p_hyd and P8W = p_hyd_w):
  u_phy, v_phy  the two-point means of U and V onto the mass points;
  t_phy         (T + t0) pi_phy, with T the dry perturbation potential temperature of the history (use_theta_m = 1
                writes THM for the moist one) and pi_phy = ((P + PB)/p1000mb)^(R_d/c_p);
  p_hyd_w       phy_prep's recursion from the lid, p_hyd_w[k] = p_hyd_w[k+1] - (1 + q_tot)(c1h mu_t + c2h) dnw,
                q_tot the sum of the six moist species, and p_hyd the mean of its two interfaces. NOT the history's
                P_HYD, which differs from that recursion by up to 4.9e-4 of its maximum at frame 0 (it is not the
                field phy_prep makes at step 1), and with which the drag comes out 1.6e-4 of its amplitude off;
  z             the mean of the two interface heights (PH + PHB)/g;
  q_v           QVAPOR;
and the static fields VAR, CON, OA1-4, OL1-4, ELVMAX, SINALPHA, COSALPHA of the same history (they are wrfinput's).
DTAUX3D/DTAUY3D of frame 1 are what bl_gwdo_run returned at step 1. This only extracts numbers; the document's
structure and the coupling it imports are hand-written.
"""
import json
import os
import sys

import netCDF4
import numpy as np

RUN = sys.argv[1] if len(sys.argv) > 1 else '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/conus36/wrf/c2ref_gwd_steps'
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'couplings', 'gwdo_conus36_window.esm')
NX, NY = 8, 6
WINDOWS = [('rockies', 43, 56, 'the Colorado Front Range around the step-1 maximum of the drag (i = 47, j = 59, 0-based), '
            'where most columns have the drag switched off by the low-level flow'),
           ('northeast', 109, 72, 'the north-east of the domain, where every column produces drag at step 1')]
G, RD, CP, T0, P1000 = 9.81, 287.0, 7.0 * 287.0 / 2.0, 300.0, 1.0e5
REL = 1e-8   # measured worst 3.3e-9 of the domain maximum (dtauy3d, the Rockies window)


def main():
    nc = netCDF4.Dataset(os.path.join(RUN, 'wrfout_d01_2012-06-25_00:00:00'))
    f0 = lambda n: np.asarray(nc[n][0], float)
    tr = lambda a: np.moveaxis(a, [0, 1, 2], [2, 1, 0])   # (lev, y, x) -> (x, y, lev)
    U, V = f0('U'), f0('V')
    u = 0.5 * (U[:, :, 1:] + U[:, :, :-1]); v = 0.5 * (V[:, 1:, :] + V[:, :-1, :])
    p = f0('P') + f0('PB'); pi = (p / P1000) ** (RD / CP); t = (f0('T') + T0) * pi
    zw = (f0('PH') + f0('PHB')) / G; z = 0.5 * (zw[1:] + zw[:-1])
    mut = f0('MU') + f0('MUB'); c1h, c2h, dnw = f0('C1H'), f0('C2H'), f0('DNW'); nl = c1h.shape[0]
    qtot = sum(f0(n) for n in ('QVAPOR', 'QCLOUD', 'QRAIN', 'QICE', 'QSNOW', 'QGRAUP'))
    pw = np.empty((nl + 1,) + mut.shape); pw[nl] = float(nc['P_TOP'][0])
    for k in range(nl - 1, -1, -1):
        pw[k] = pw[k + 1] - (1.0 + qtot[k]) * (c1h[k] * mut + c2h[k]) * dnw[k]
    ph = 0.5 * (pw[1:] + pw[:-1])
    qv = f0('QVAPOR')
    dx = float(nc.DX); dt = 180.0
    tx, ty = tr(np.asarray(nc['DTAUX3D'][1], float)), tr(np.asarray(nc['DTAUY3D'][1], float))
    sx, sy = float(np.abs(tx).max()), float(np.abs(ty).max())
    cols3 = {'u_phy': u, 'v_phy': v, 'T': t, 'q_v': qv, 'p_hyd': ph, 'p_hyd_w': pw, 'exner': pi, 'z_c': z}
    cols2 = {'sina': 'SINALPHA', 'cosa': 'COSALPHA', 'var': 'VAR', 'con': 'CON', 'elvmax': 'ELVMAX',
             **{f'oa{i}': f'OA{i}' for i in range(1, 5)}, **{f'ol{i}': f'OL{i}' for i in range(1, 5)}}
    tests = []
    for name, i0, j0, where in WINDOWS:
        xs, ys = slice(i0, i0 + NX), slice(j0, j0 + NY)
        ov = {f'WinIn.{k}': tr(a)[xs, ys].tolist() for k, a in cols3.items()}
        ov.update({f'WinIn.{k}': f0(n).T[xs, ys].tolist() for k, n in cols2.items()})
        wx, wy = tx[xs, ys], ty[xs, ys]
        on = int(np.sum(np.abs(wx).max(axis=2) + np.abs(wy).max(axis=2) > 0))
        def chk(var, ref, scale):
            return {'variable': f'Gwd.{var}', 'time': 0.0, 'reduce': 'Linf_error', 'expected': 0.0,
                    'tolerance': {'abs': REL * scale, 'rel': 0.0},
                    'reference': {'op': 'faq', 'output_idx': ['i', 'j', 'k'], 'args': [],
                                  'ranges': {'i': {'from': 'x'}, 'j': {'from': 'y'}, 'k': {'from': 'lev'}},
                                  'expr': {'op': 'index', 'args': [{'op': 'const', 'args': [], 'value': ref.tolist()},
                                                                   'i', 'j', 'k']}}}
        tests.append({
            'id': f'gwdo_conus36_step1_{name}',
            'description': (f'Big step 1 of the coarse-CONUS stage S5a reference (conus36/wrf/c2ref_gwd_steps: WRF 4.8 r8 '
                            f'consist build, consist_r8_1core with cu_physics = 0, gwd_opt = 1), the 8 x 6 window at '
                            f'i = {i0}..{i0 + NX - 1}, j = {j0}..{j0 + NY - 1} (0-based mass points), over {where}; '
                            f'{on} of its 48 columns produce drag. Inputs rebuilt from history frame 0 by '
                            f'tools/mk_gwdo_window_test.py; the expected values are WRF\'s DTAUX3D and DTAUY3D of frame 1, '
                            f'which bl_gwdo_run returned at step 1. Each assertion is the Linf error over the window, '
                            f'bounded by {REL:g} times the field\'s largest |WRF value| over the whole domain at that step, '
                            f'rel 0 (measured worst 3.3e-9 over both windows; the columns that produce drag are reproduced '
                            f'level by level, and any switched off are exactly 0 in both).'),
            'time_span': {'start': 0.0, 'end': 0.0},
            'parameter_overrides': ov,
            'assertions': [chk('dtaux3d', wx, sx), chk('dtauy3d', wy, sy)]})

    def p(units, shape, desc, default=0.0):
        d = {'type': 'parameter', 'units': units, 'default': default, 'description': desc}
        if shape:
            d['shape'] = shape
        return d
    m3, mw, m2 = ['x', 'y', 'lev'], ['x', 'y', 'lev_nodes'], ['x', 'y']
    win = {
        'u_phy': p('m/s', m3, 'Mass-point x wind (WRF u_phy).'), 'v_phy': p('m/s', m3, 'Mass-point y wind (WRF v_phy).'),
        'T': p('K', m3, 'Temperature (WRF t_phy).', 280.0), 'q_v': p('kg/kg', m3, 'Water vapour (WRF qv_curr).'),
        'p_hyd': p('Pa', m3, 'Hydrostatic layer pressure (WRF p_hyd).', 5e4),
        'p_hyd_w': p('Pa', mw, 'Hydrostatic interface pressure (WRF p_hyd_w).', 5e4),
        'exner': p('1', m3, 'Exner function (WRF pi_phy).', 0.8), 'z_c': p('m', m3, 'Layer-centre height above sea level (WRF z).'),
        **{k: p('m' if k in ('var', 'elvmax') else '1', m2, f'WRF {n}.') for k, n in cols2.items()},
        'dx_xy': p('m', m2, 'Grid length dx2d.', dx), 'dt_xy': p('s', m2, 'Time step dtbl.', dt),
        'dx_factor_xy': p('1', m2, 'gwd_dx_factor.', 2.0), 'if_nonhyd_xy': p('1', m2, 'gwd_if_nonhyd (true).', 1.0),
        'du_gwd_dt': p('m/s^2', m3, 'Receives GWDO\'s x-wind tendency, as WRFPhysicsInterface.du_gwd_dt does.'),
        'dv_gwd_dt': p('m/s^2', m3, 'Receives GWDO\'s y-wind tendency.')}
    doc = {
        'esm': '2.4.0',
        'metadata': {'name': 'gwdo_conus36_window', 'license': 'MIT',
                     'description': ('The orographic gravity-wave drag (gwd_opt = 1) lifted over [x, y] and wired by '
                                     'couplings/lib/eqweather_3d_gwdo_coupling.esm, exactly as the coarse-CONUS stage '
                                     'S5a run mounts it (couplings/eqweather_real_gwd_conus36.esm), on two 8 x 6 x 40 '
                                     'windows of that stage\'s WRF reference, against WRF\'s own DTAUX3D and DTAUY3D. '
                                     'WinIn stands in for every role of the coupling (the physics interface, phy_prep, '
                                     'the moisture, the wrfinput statics, dx and dt) and carries the PBL driver\'s time-n '
                                     'column of step 1 as tools/mk_gwdo_window_test.py rebuilds it from history frame 0. '
                                     'What it checks beyond the component tests: which of phy_prep\'s fields reach which '
                                     'GWDO input (the hydrostatic p_hyd and p_hyd_w, pi_phy from the full pressure, z '
                                     'above sea level), the map rotation, dx and the two namelist settings, on real '
                                     'terrain at the 36 km grid.')},
        'metaparameters': {'NX': {'type': 'integer', 'default': NX, 'description': 'Window columns along x.'},
                           'NY': {'type': 'integer', 'default': NY, 'description': 'Window rows along y.'},
                           'NLEV': {'type': 'integer', 'default': nl, 'description': 'Eta layers.'}},
        'index_sets': {'x': {'kind': 'interval', 'size': 'NX'}, 'y': {'kind': 'interval', 'size': 'NY'},
                       'lev': {'kind': 'interval', 'size': 'NLEV'},
                       'lev_nodes': {'kind': 'interval', 'size': {'op': '+', 'args': ['NLEV', 1]}}},
        'models': {
            'WinIn': {'variables': win, 'equations': [], 'tests': tests},
            'Gwd': {'ref': '../components/atmospheric_dynamics/gwdo/momentum_tendency.esm', 'bindings': {'NLEV': 'NLEV'},
                    'lift_over': ['x', 'y'], 'expression_template_imports': [{'ref': 'tests/gwdo_couple_inputs.esm'}]}},
        'coupling': [{'type': 'coupling_import', 'ref': 'lib/eqweather_3d_gwdo_coupling.esm',
                      'bind': {'Phys': 'WinIn', 'Prep': 'WinIn', 'Moist': 'WinIn', 'Gwd': 'Gwd', 'GwdIn': 'WinIn',
                               'Grid': 'WinIn', 'Step': 'WinIn'},
                      'description': 'the coupling under test, every role but GWDO bound to the window\'s inputs'}]}
    with open(OUT, 'w') as fh:
        json.dump(doc, fh, indent=1)
        fh.write('\n')
    print(f'wrote {OUT}: {len(tests)} tests')


if __name__ == '__main__':
    main()
