#!/usr/bin/env python3
"""Write couplings/ntiedtke_conus36_window.esm: New Tiedtke (cu_physics = 16) lifted over [x, y] with its WRF-side column
adapter and held state, wired by couplings/lib/eqweather_3d_ntiedtke_coupling.esm, on two 8 x 6 x 40 windows of the
coarse-CONUS full reference (conus36/wrf/c2ref_full_steps), checked against WRF's own cumulus tendencies and RAINCV/RAINC of
big step 1.

usage: mk_ntiedtke_window_test.py [<wrf run dir>]

The inputs are the cumulus driver's time-n column at step 1, rebuilt from history frame 0 as phy_prep forms it:
  t_phy, pi_phy  th_phy pi_phy, th_phy = (THM + t0)/(1 + (R_v/R_d) q_v) as phy_prep forms it from the moist theta (use_theta_m = 1),
                 and pi_phy = ((P + PB)/p1000mb)^(R_d/c_p);
  rho            (1 + q_v)/alt, alt from the equation of state at frame 0, (R_d/p1000mb) theta_m ((P + PB)/p1000mb)^(-c_v/c_p)
                 (the history carries no ALT);
  dz8w           the differences of the interface heights (PH + PHB)/g;
  p_hyd_w, p_hyd phy_prep's recursion from the lid with the six moist species and its mean (as mk_gwdo_window_test.py);
  u_phy, v_phy   the two-point means of U and V; w = W; q_v = QVAPOR; mass = c1h (MU + MUB) + c2h; msfty = MAPFAC_MY;
  HFX, QFX       of history frame 1: what the surface driver left at step 1, which the cumulus driver then read.
The forcing is zero at step 1 (cu_ntiedtke_pre_run, itimestep == 1), which the held state's first-step switch reproduces,
so RTHRATEN, RTHBLTEN, RQVBLTEN and the held advection are not needed. Expected: the history's R*CUTEN of frame 1, which
calculate_phy_tend coupled with the time-n mass and phy_prep_part2 uncoupled with frame 1's, so they are multiplied back
by mass(frame 1)/mass(frame 0); RAINCV and RAINC of frame 1. This only extracts numbers; the document's structure and the
coupling it imports are hand-written.
"""
import json
import os
import sys

import netCDF4
import numpy as np

RUN = sys.argv[1] if len(sys.argv) > 1 else '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/conus36/wrf/c2ref_full_steps'
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'couplings', 'ntiedtke_conus36_window.esm')
NX, NY = 8, 6
WINDOWS = [('southeast', 101, 11, 'the south-east coast and the Atlantic beside it, where 33 of the 48 columns rain at step 1'),
           ('northeast', 101, 66, 'land in the north-east, where 24 of the 48 columns rain at step 1')]
G, RD, CP, T0, P1000 = 9.81, 287.0, 7.0 * 287.0 / 2.0, 300.0, 1.0e5
RV = 461.6
REL = 3e-6     # against WRF: measured worst 9.5e-7 of the domain maximum (rqccuten, south-east); see the test description
REL_K = 1e-9   # against the kernel replay of the same inputs
KERNEL = '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/ntiedtke_s5/conus_win'
OUTS = [('rthcuten', 'RTHCUTEN'), ('rqvcuten', 'RQVCUTEN'), ('rqccuten', 'RQCCUTEN'), ('rqicuten', 'RQICUTEN'),
        ('rucuten', 'RUCUTEN'), ('rvcuten', 'RVCUTEN')]


NDEP_DESC = ("Departure levels New Tiedtke's cutypen scan tries, (NLEV - 2) - (NLEV/2 + 1) + 1 with Fortran integer division: 18 for the 40 eta "
             "layers. Bound into the scheme with NLEV; the scheme's own default, 28, is for NLEV = 59.")

def main():
    nc = netCDF4.Dataset(os.path.join(RUN, 'wrfout_d01_2012-06-25_00:00:00'))
    f = lambda n, t=0: np.asarray(nc[n][t], float)
    tr = lambda a: np.moveaxis(a, [0, 1, 2], [2, 1, 0])   # (lev, y, x) -> (x, y, lev)
    U, V = f('U'), f('V')
    u = 0.5 * (U[:, :, 1:] + U[:, :, :-1]); v = 0.5 * (V[:, 1:, :] + V[:, :-1, :])
    p = f('P') + f('PB'); pi = (p / P1000) ** (RD / CP)
    qv = f('QVAPOR')
    t = (f('THM') + T0) / (1.0 + RV / RD * qv) * pi
    alt = (RD / P1000) * (f('THM') + T0) * (p / P1000) ** (-(CP - RD) / CP)
    rho = (1.0 + qv) / alt
    zw = (f('PH') + f('PHB')) / G; dz8w = zw[1:] - zw[:-1]
    c1h, c2h, dnw = f('C1H'), f('C2H'), f('DNW'); nl = c1h.shape[0]
    mut0 = f('MU') + f('MUB'); mut1 = f('MU', 1) + f('MUB', 1)
    mass0 = c1h[:, None, None] * mut0 + c2h[:, None, None]; mass1 = c1h[:, None, None] * mut1 + c2h[:, None, None]
    qtot = sum(f(n) for n in ('QVAPOR', 'QCLOUD', 'QRAIN', 'QICE', 'QSNOW', 'QGRAUP'))
    pw = np.empty((nl + 1,) + mut0.shape); pw[nl] = float(nc['P_TOP'][0])
    for k in range(nl - 1, -1, -1):
        pw[k] = pw[k + 1] - (1.0 + qtot[k]) * (c1h[k] * mut0 + c2h[k]) * dnw[k]
    ph = 0.5 * (pw[1:] + pw[:-1])
    dx = float(nc.DX); dt = 180.0
    global NLEV_K; NLEV_K = nl
    exp3 = {n: tr(f(w, 1) * mass1 / mass0) for n, w in OUTS}
    raincv, rainc = f('RAINCV', 1).T, f('RAINC', 1).T
    cols3 = {'u_phy': u, 'v_phy': v, 'w': f('W'), 'T': t, 'q_v': qv, 'rho': rho, 'dz8w': dz8w, 'p_hyd': ph, 'p_hyd_w': pw,
             'exner': pi, 'mass': mass0}
    cols2 = {'msfty': f('MAPFAC_MY'), 'xland': f('XLAND'), 'hfx_next': f('HFX', 1), 'qfx_next': f('QFX', 1), 'rainbl': np.zeros_like(f('HFX'))}
    scale = {n: float(np.abs(a).max()) for n, a in exp3.items()}
    scale['raincv'] = float(np.abs(raincv).max()); scale['rainc_next'] = float(np.abs(rainc).max())
    tests = []
    for name, i0, j0, where in WINDOWS:
        xs, ys = slice(i0, i0 + NX), slice(j0, j0 + NY)
        ov = {f'WinIn.{k}': tr(a)[xs, ys].tolist() for k, a in cols3.items()}
        ov.update({f'WinIn.{k}': a.T[xs, ys].tolist() for k, a in cols2.items()})

        def chk(var, ref):
            sh = ['i', 'j', 'k'][:ref.ndim]
            rng = dict(zip(sh, [{'from': 'x'}, {'from': 'y'}, {'from': 'lev'}]))
            nm = var.split('.')[-1]
            return {'variable': var, 'time': 0.0, 'reduce': 'Linf_error', 'expected': 0.0,
                    'tolerance': {'abs': REL * scale[nm], 'rel': 0.0},
                    'reference': {'op': 'faq', 'output_idx': sh, 'args': [], 'ranges': rng,
                                  'expr': {'op': 'index', 'args': [{'op': 'const', 'args': [], 'value': ref.tolist()}] + sh}}}
        asserts = [chk(f'CuCol.{n}', exp3[n][xs, ys]) for n, _ in OUTS]
        asserts += [chk('CuSt.raincv', raincv[xs, ys]), chk('CuSt.rainc_next', rainc[xs, ys])]
        # the kernel replay (ntiedtke_driver, real64) of the same columns, built by mk_ntiedtke_window_flats.py
        kv = json.load(open(os.path.join(KERNEL, f'{name}_kernel.json'))); kv = kv.get('vars', kv)
        kg = lambda n: np.asarray(kv[n].get('data', kv[n]) if isinstance(kv[n], dict) else kv[n], float)
        for n, _ in OUTS:
            a = kg(n).reshape(NLEV_K, NX * NY).T.reshape(NY, NX, NLEV_K).transpose(1, 0, 2)   # columns j-major, i fastest
            c = chk(f'CuCol.{n}', a); c['tolerance']['abs'] = REL_K * scale[n]; asserts.append(c)
        zr = kg('zprecc').reshape(NY, NX).T
        c = chk('CuSt.raincv', zr); c['tolerance']['abs'] = 2.0 ** -23 * scale['raincv']; asserts.append(c)   # zprecc is rounded to binary32 (FORTRAN_BUGS N142)
        on = int(np.sum(raincv[xs, ys] > 0))
        tests.append({
            'id': f'ntiedtke_conus36_step1_{name}',
            'description': (f'Big step 1 of the coarse-CONUS full reference (conus36/wrf/c2ref_full_steps: WRF 4.8 r8 consist build, '
                            f'consist_r8_1core, cu_physics = 16 with cudt = 0), the 8 x 6 window at i = {i0}..{i0 + NX - 1}, '
                            f'j = {j0}..{j0 + NY - 1} (0-based mass points), over {where}; {on} of its 48 columns rain. Inputs '
                            f'rebuilt from history frame 0 (HFX, QFX from frame 1) by tools/mk_ntiedtke_window_test.py; the '
                            f'expected values are WRF\'s R*CUTEN of frame 1 brought back to the time-n mass, and RAINCV and RAINC '
                            f'of frame 1. Each assertion is the Linf error over the window, bounded by {REL:g} times the field\'s '
                            f'largest |WRF value| over the whole domain at that step, rel 0 (measured worst 9.5e-7). That '
                            f'residual is the input reconstruction, not the scheme: the scheme amplifies its inputs strongly '
                            f'(a 1e-6 relative change of T moves the window\'s RAINCV by 2.6e-4 relative, measured on the kernel), '
                            f'and the same columns replayed through cu_ntiedtke_run itself (the real64 kernel driver, '
                            f'tools/mk_ntiedtke_window_flats.py) reproduce WRF no better. The second set of assertions holds '
                            f'the document to that replay at {REL_K:g} of the domain maximum (RAINCV at 2^-23, the kernel '
                            f'rounding zprecc to binary32: FORTRAN_BUGS N142): an independent transcription of '
                            f'cu_ntiedtke_pre_run and post_run, so the column reversal, heights, pressure velocity and land '
                            f'flag are checked to round-off.'),
            'time_span': {'start': 0.0, 'end': 0.0},
            'parameter_overrides': ov,
            'assertions': asserts})

    def p(units, shape, desc, default=0.0):
        d = {'type': 'parameter', 'units': units, 'default': default, 'description': desc}
        if shape:
            d['shape'] = shape
        return d
    m3, mw, m2 = ['x', 'y', 'lev'], ['x', 'y', 'lev_nodes'], ['x', 'y']
    win = {
        'u_phy': p('m/s', m3, 'Mass-point x wind (WRF u_phy).'), 'v_phy': p('m/s', m3, 'Mass-point y wind (WRF v_phy).'),
        'w': p('m/s', mw, 'Vertical velocity at the interfaces (WRF w_2).'),
        'T': p('K', m3, 'Temperature (WRF t_phy).', 280.0), 'q_v': p('kg/kg', m3, 'Water vapour (WRF qv_curr).'),
        'rho': p('kg/m^3', m3, 'Density (WRF rho).', 1.0), 'dz8w': p('m', m3, 'Layer thickness (WRF dz8w).', 100.0),
        'p_hyd': p('Pa', m3, 'Hydrostatic layer pressure (WRF p_hyd).', 5e4),
        'p_hyd_w': p('Pa', mw, 'Hydrostatic interface pressure (WRF p_hyd_w).', 5e4),
        'exner': p('1', m3, 'Exner function (WRF pi_phy).', 0.8), 'mass': p('Pa', m3, 'Layer mass c1h mu_t + c2h.', 9e4),
        'rthraten_uncoupled': p('K/s', m3, 'RTHRATEN, unused at step 1.'), 'dth_dt': p('K/s', m3, 'RTHBLTEN, unused at step 1.'),
        'dqv_dt': p('1/s', m3, 'RQVBLTEN, unused at step 1.'),
        'msfty': p('1', m2, 'Map factor msfty.', 1.0), 'xland': p('1', m2, 'XLAND.', 1.0),
        'hfx_next': p('W/m^2', m2, 'HFX the surface driver left at step 1.'),
        'qfx_next': p('kg/(m^2*s)', m2, 'QFX the surface driver left at step 1.'),
        'rainbl': p('mm', m2, 'RAINBL before the scheme runs (zero: this window starts from Noah having read it).'),
        'dx_xy': p('m', m2, 'Grid length dx2d.', dx), 'dt_xy': p('s', m2, 'Time step dt (stepcu = 1).', dt),
        **{f'd{k}_cu_dt': p(u, m3, f'Receives the cumulus {k} tendency, as WRFPhysicsInterface.d{k}_cu_dt does.')
           for k, u in [('th', 'K/s'), ('qv', '1/s'), ('qc', '1/s'), ('qi', '1/s'), ('u', 'm/s^2'), ('v', 'm/s^2')]}}
    doc = {
        'esm': '2.4.0',
        'metadata': {'name': 'ntiedtke_conus36_window', 'license': 'MIT',
                     'description': ('New Tiedtke (cu_physics = 16) lifted over [x, y] with its WRF-side column adapter '
                                     '(components/atmospheric_dynamics/ntiedtke/ntiedtke_wrf_columns.esm) and the held cumulus state '
                                     '(couplings/lib/eqweather_3d_cumulus_state.esm), wired by couplings/lib/eqweather_3d_ntiedtke_coupling.esm '
                                     'exactly as the coarse-CONUS stage S5 run mounts them (couplings/eqweather_real_cu_conus36.esm), on two '
                                     '8 x 6 x 40 windows of the full WRF reference, against WRF\'s own cumulus tendencies and RAINCV/RAINC of '
                                     'big step 1. WinIn stands in for every other role of the coupling (the physics interface, phy_prep, the '
                                     'moisture, the host, the surface fields, XLAND, dx and dt) and carries the cumulus driver\'s time-n column '
                                     'of step 1 as tools/mk_ntiedtke_window_test.py rebuilds it from history frame 0. What it checks beyond the '
                                     'component tests: which of phy_prep\'s fields reach which argument, the column reversal both ways, the '
                                     'pressure velocity and heights of the pre-run step, the land flag, the first-step forcing switch, and '
                                     'RAINCV/RAINC, on real columns at the 36 km grid.')},
        'metaparameters': {'NX': {'type': 'integer', 'default': NX, 'description': 'Window columns along x.'},
                           'NY': {'type': 'integer', 'default': NY, 'description': 'Window rows along y.'},
                           'NLEV': {'type': 'integer', 'default': nl, 'description': 'Eta layers.'},
                           'NDEP': {'type': 'integer', 'default': (nl - 2) - (nl // 2 + 1) + 1, 'description': NDEP_DESC}},
        'index_sets': {'x': {'kind': 'interval', 'size': 'NX'}, 'y': {'kind': 'interval', 'size': 'NY'},
                       'lev': {'kind': 'interval', 'size': 'NLEV'},
                       'lev_nodes': {'kind': 'interval', 'size': {'op': '+', 'args': ['NLEV', 1]}}},
        'models': {
            'WinIn': {'variables': win, 'equations': [], 'tests': tests},
            'Cu': {'ref': '../components/atmospheric_dynamics/ntiedtke/ntiedtke.esm', 'bindings': {'NLEV': 'NLEV', 'NDEP': 'NDEP'},
                   'lift_over': ['x', 'y'], 'expression_template_imports': [{'ref': 'tests/ntiedtke_couple_inputs.esm'}]},
            'CuCol': {'ref': '../components/atmospheric_dynamics/ntiedtke/ntiedtke_wrf_columns.esm', 'bindings': {'NLEV': 'NLEV'},
                      'lift_over': ['x', 'y']},
            'CuSt': {'ref': 'lib/eqweather_3d_cumulus_state.esm', 'model': 'EqWeatherCumulus',
                     'bindings': {'NX': 'NX', 'NY': 'NY', 'NLEV': 'NLEV'}}},
        'coupling': [{'type': 'coupling_import', 'ref': 'lib/eqweather_3d_ntiedtke_coupling.esm',
                      'bind': {'Phys': 'WinIn', 'Prep': 'WinIn', 'Moist': 'WinIn', 'Host': 'WinIn', 'Lag': 'WinIn', 'Land': 'WinIn', 'Grid': 'WinIn',
                               'Step': 'WinIn', 'Cu': 'Cu', 'CuCol': 'CuCol', 'CuSt': 'CuSt'},
                      'description': 'the coupling under test, every role but the cumulus scheme, its adapter and its held state bound to the window\'s inputs'}]}
    with open(OUT, 'w') as fh:
        json.dump(doc, fh, indent=1)
        fh.write('\n')
    print(f'wrote {OUT}: {len(tests)} tests; scales {scale}')


if __name__ == '__main__':
    main()
