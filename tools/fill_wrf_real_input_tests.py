#!/usr/bin/env python3
"""Fill the tests of couplings/wrf_real_input_conus36.esm and couplings/wrf_real_lbc_conus36.esm.

usage: fill_wrf_real_input_tests.py        (needs netCDF4: module load python/3.11.11 and data/eqwefic/conus36/venv)

wrf_real_input_conus36: sample points of every field couplings/lib/wrf_real_input.esm permutes, its vertical
  coordinate, scalars and boundary strips, against netCDF4 reads of the same files (the dynamics-only reference's
  wrfinput_d01/wrfbdy_d01), at t = 0 and t = 12000 s (second boundary record).
wrf_real_lbc_conus36: the chain WRFRealInput -> WRFLateralBoundaryFrame -> WRFLateralRelaxation on the full
  125 x 85 x 40 domain at t = 0 (WRF's big step 1, dtbc 180 s), against the lbc / lbc_q / lbc_rk dumps of that step
  (data/eqwefic/conus36/lbc, ctessum-claude/WRF acff585b) at sample points on every ring and corner.

The probe variables and their wiring are rewritten each time; only the expected numbers come from the files.
"""
import json
import os

import netCDF4
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..')
DATA = '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/conus36'
CASE = f'{DATA}/wrf/stock_r8_1core_dynonly'
DUMPS = f'{DATA}/lbc/run/dumps'
LINK = '../local_data/conus36/wrf/stock_r8_1core_dynonly'   # relative to couplings/; local_data is a gitignored link
NX, NY, NL = 125, 85, 40
SUBST = {'wrfinput': f'{LINK}/wrfinput_d01', 'wrfbdy': f'{LINK}/wrfbdy_d01'}
NEEDS = ('Needs the gitignored local_data link at the repository root (local_data -> '
         '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic); a checkout without it fails at the read, not at load.')


def idx(a, *ix):
    return {'op': 'index', 'args': [a, *ix]}


def probe_doc(name, desc, models, probes_by_test, coupling=None, extra_vars=None, extra_eqs=None):
    V, E = dict(extra_vars or {}), list(extra_eqs or [])
    for _, _, plist in probes_by_test:
        for n, ex, _ in plist:
            if n not in V:
                V[n] = {'type': 'unknown', 'units': '1', 'description': 'probe'}
                E.append({'lhs': n, 'rhs': ex})
    tests = [{'id': tid, 'description': tdesc, 'time_span': {'start': t, 'end': t}, 'tolerance': {'rel': 1e-12},
              'assertions': [{'variable': f'Check.{n}', 'time': t, 'expected': v} for n, _, v in plist]}
             for tid, (tdesc, t), plist in probes_by_test]
    models = dict(models)
    models['Check'] = dict(models.get('Check', {}), variables=V, equations=E, tests=tests)
    doc = {'esm': '2.4.0', 'metadata': {'name': name, 'license': 'MIT', 'description': desc + ' ' + NEEDS},
           'domain': {'temporal': {'reference_time': '2012-06-25T00:00:00Z'}}, 'models': models}
    if coupling:
        doc['coupling'] = coupling
    p = os.path.join(ROOT, 'couplings', name + '.esm')
    json.dump(doc, open(p, 'w'), indent=1)
    print(p, sum(len(x[2]) for x in probes_by_test), 'assertions')


def input_doc():
    fi, fb = netCDF4.Dataset(f'{CASE}/wrfinput_d01'), netCDF4.Dataset(f'{CASE}/wrfbdy_d01')
    probes = []
    for c, fn, (i, j, k) in [('u', 'U', (61, 41, 6)), ('u', 'U', (126, 85, 40)), ('v', 'V', (125, 86, 1)), ('w', 'W', (10, 20, 41)),
                             ('ph', 'PH', (100, 3, 41)), ('phb', 'PHB', (7, 80, 1)), ('theta_p', 'THM', (1, 1, 1)),
                             ('theta_p', 'THM', (64, 40, 12)), ('theta_dry', 'T', (64, 40, 12)), ('t_init', 'T_INIT', (125, 85, 40)),
                             ('p', 'P', (50, 50, 20)), ('pb', 'PB', (33, 44, 2)), ('qv', 'QVAPOR', (70, 30, 1))]:
        probes.append((f'{c}_{i}_{j}_{k}', idx(f'In.{c}', i, j, k), float(fi.variables[fn][0, k - 1, j - 1, i - 1])))
    for c, fn, (i, j) in [('mu', 'MU', (12, 77)), ('mub', 'MUB', (125, 1)), ('hgt', 'HGT', (80, 40)), ('msftx', 'MAPFAC_MX', (1, 85)),
                          ('msfty', 'MAPFAC_MY', (64, 43)), ('msfux', 'MAPFAC_UX', (126, 1)), ('msfuy', 'MAPFAC_UY', (1, 40)),
                          ('msfvx', 'MAPFAC_VX', (3, 86)), ('msfvy', 'MAPFAC_VY', (125, 1)), ('msfvx_inv', 'MF_VX_INV', (60, 60)),
                          ('f', 'F', (10, 10)), ('e', 'E', (120, 80)), ('sina', 'SINALPHA', (1, 1)), ('cosa', 'COSALPHA', (125, 85)),
                          ('xlat', 'XLAT', (63, 43)), ('xlong', 'XLONG', (63, 43))]:
        probes.append((f'{c}_{i}_{j}', idx(f'In.{c}', i, j), float(fi.variables[fn][0, j - 1, i - 1])))
    for fn, k in [('C2F', 41), ('RDNW', 1), ('C1H', 40)]:
        probes.append((f'{fn}_{k}', idx(f'In.{fn}', k), float(fi.variables[fn][0, k - 1])))
    for fn in ['P_TOP', 'RDX', 'CFN1', 'TISO']:
        probes.append((fn, f'In.{fn}', float(fi.variables[fn][0])))
    bdy = [('U_BXS', (1, 6, 41)), ('U_BTYE', (5, 40, 126)), ('MU_BTXS', (1, 1)), ('PH_BYS', (2, 41, 100)), ('QVAPOR_BTXE', (3, 1, 85)),
           ('T_BYE', (1, 20, 1)), ('V_BXE', (4, 10, 86))]
    per_t = {}
    for t, rec in ((0.0, 0), (12000.0, 1)):
        per_t[t] = [(f'{fn}_' + '_'.join(map(str, ix)), idx(f'In.{fn}', *ix), float(fb.variables[fn][(rec,) + tuple(i - 1 for i in ix)]))
                    for fn, ix in bdy]
        per_t[t].append(('dtbc', 'In.dtbc', t - 10800 * np.floor(t / 10800) + 180))
    probe_doc('wrf_real_input_conus36',
              'Checks couplings/lib/wrf_real_input.esm on the coarse-CONUS case (real.exe output of the dynamics-only '
              'reference, 2012-06-25 00Z, 36 km, 125 x 85 x 40): sample points of every permuted field, the vertical '
              'coordinate, scalars and the boundary strips against netCDF4 reads of the same files, at t = 0 and t = 12000 s '
              '(second boundary record). Values from tools/fill_wrf_real_input_tests.py.',
              {'Check': {'subsystems': {'In': {'ref': 'lib/wrf_real_input.esm', 'url_substitutions': SUBST}}}},
              [('wrfinput_t0', ('Permuted wrfinput fields, the vertical coordinate, scalars, the boundary strips of record 1 and '
                                'dtbc = dt at t = 0.', 0.0), probes + per_t[0.0]),
               ('wrfbdy_t12000', ('The wrfbdy strips at t = 12000 s read the record in force (record 2, 03Z) and dtbc = '
                                  '(t - 10800) + dt = 1380 s.', 12000.0), per_t[12000.0])])


def load(name, call):
    v = json.load(open(f'{DUMPS}/esm_dump_{name}_{call}.json'))['vars']
    return {k: (np.array(x['data'], dtype=float).reshape(x['shape'], order='F') if x['shape']
                else float(np.array(x['data'], dtype=float).ravel()[0])) for k, x in v.items()}


def lbc_doc():
    d, q, r = load('lbc', 1), load('lbc_q', 1), load('lbc_rk', 1)
    assert d['dtbc'] == 180.0 and r['rk_step'] == 1.0
    # sample points: corners, mid-edges, every ring 1..5 and an interior point, on each staggering
    def pts(ex, ey):
        out = []
        for di in (0, 1, 2, 3, 4):
            out += [(1 + di, 1 + di), (ex - di, ey - di), (1 + di, ey // 2), (ex // 2, ey - di), (ex - di, 2 + di)]
        out.append((ex // 2, ey // 2))
        return sorted(set(out))
    ks = (1, 17, 40)
    probes = []
    rel = {'T': ('relax_T', d['t_relax'], (NX, NY)), 'PH': ('relax_PH', d['ph_relax'], (NX, NY)),
           'QV': ('relax_QV', q['qv_tend_post'] - q['qv_tend_pre'], (NX, NY))}
    for f, (var, arr, (ex, ey)) in rel.items():
        for (i, j) in pts(ex, ey):
            dd = 1 + min(i - 1, ex - i, j - 1, ey - j)
            if f == 'QV' and dd == 1:
                continue   # the ring-1 increment there is spec_bdy_scalar's, not the relaxation
            for k in ks:
                probes.append((f'{var}_{i}_{j}_{k}', idx(f'Relax.{var}', i, j, k), float(arr[i - 1, k - 1, j - 1])))
    for (i, j) in pts(NX, NY):
        probes.append((f'relax_MU_{i}_{j}', idx('Relax.relax_MU', i, j), float(d['mu_tend_relax'][i - 1, j - 1])))
    for var, key, (ex, ey), three in (('dU_spec', 'ru_tend_spec', (NX + 1, NY), True), ('dV_spec', 'rv_tend_spec', (NX, NY + 1), True),
                                      ('dTh_spec', 't_tend_spec', (NX, NY), True), ('dPHc_spec', 'ph_tend_spec', (NX, NY), True),
                                      ('dmu_spec', 'mu_tend_spec', (NX, NY), False)):
        for (i, j) in pts(ex, ey):
            dd = 1 + min(i - 1, ex - i, j - 1, ey - j)
            for k in (ks if three else (None,)):
                val = (r[key][i - 1, k - 1, j - 1] if three else r[key][i - 1, j - 1]) if dd == 1 else 0.0
                n = f'{var}_{i}_{j}' + (f'_{k}' if three else '')
                probes.append((n, idx(f'Frame.{var}', i, j, k) if three else idx(f'Frame.{var}', i, j), float(val)))
    sizes = {'NX': 'NX', 'NY': 'NY', 'NLEV': 'NLEV'}   # bound to the document's metaparameters
    r_ = '${ESD_ROOT}/grids/wrf_arw_c/rules/'
    rules = [{'ref': f'{r_}{n}.esm', 'bindings': sizes} for n in
             ['wrf_diff_x_open', 'wrf_diff_y_open', 'wrf_div_x', 'wrf_div_y', 'wrf_diff_x_v_open', 'wrf_div_x_v', 'wrf_diff_y_u_open',
              'wrf_div_y_u', 'wrf_diff_x_w_open', 'wrf_div_x_w', 'wrf_diff_y_w_open', 'wrf_div_y_w', 'wrf_diff_x_2d_open',
              'wrf_div_x_2d', 'wrf_diff_y_2d_open', 'wrf_div_y_2d']]
    comp = '../components/atmospheric_dynamics/wrf_arw_3d/'
    models = {
        'In': {'ref': 'lib/wrf_real_input.esm', 'url_substitutions': SUBST, 'bindings': dict(sizes, SPEC_BDY_WIDTH=5)},
        'Frame': {'ref': comp + 'lateral_boundary_frame.esm', 'bindings': dict(sizes, SPEC_BDY_WIDTH=5)},
        'Relax': {'ref': comp + 'lateral_relaxation.esm', 'bindings': dict(sizes, SPEC_BDY_WIDTH=5), 'operator_imports': rules},
    }
    # the state at t = 0 is the input itself; mu_t = mu' + mu_b is the one quantity formed here
    xv = {'mu_in': {'type': 'parameter', 'units': 'Pa', 'shape': ['x', 'y'], 'default': 0.0, 'description': "mu' of the input"},
          'mub_in': {'type': 'parameter', 'units': 'Pa', 'shape': ['x', 'y'], 'default': 0.0, 'description': 'mu_b of the input'},
          'mut': {'type': 'unknown', 'units': 'Pa', 'shape': ['x', 'y'], 'description': 'total dry column mass mu_t = mu_b + mu\''}}
    xe = [{'lhs': 'mut', 'rhs': {'op': '+', 'args': ['mu_in', 'mub_in']}}]
    vm = lambda a, b, s: {'type': 'variable_map', 'from': a, 'to': b, 'transform': 'param_to_var', 'description': s}  # noqa: E731
    coupling = [{'type': 'coupling_import', 'ref': 'lib/wrf_real_lbc_coupling.esm', 'bind': {'In': 'In', 'Frame': 'Frame', 'Relax': 'Relax'},
                 'description': 'wrfbdy strips and dtbc into the frame, its boundary values into the relaxation'},
                vm('In.mu', 'Check.mu_in', 'initial state'), vm('In.mub', 'Check.mub_in', 'base state'),
                vm('Check.mut', 'Frame.mut', 'initial mu_t'), vm('Check.mut', 'Relax.mut', 'initial mu_t'),
                vm('In.ph', 'Frame.ph', "initial phi'"), vm('In.ph', 'Relax.ph', "initial phi'"),
                vm('In.theta_p', 'Relax.theta_p', 'initial theta_m - T0'), vm('In.qv', 'Relax.qv', 'initial q_v'),
                vm('In.mu', 'Relax.mu', "initial mu'")]
    doc_index = {'metaparameters': {'NX': NX, 'NY': NY, 'NLEV': NL}}
    probe_doc('wrf_real_lbc_conus36',
              'The specified lateral boundaries on the real data, end to end: WRFRealInput (wrfinput/wrfbdy of the coarse-CONUS '
              'dynamics-only reference) -> WRFLateralBoundaryFrame -> WRFLateralRelaxation on the full 125 x 85 x 40 domain at '
              't = 0, i.e. WRF big step 1 (dtbc = 180 s, the initial state), wired by couplings/lib/wrf_real_lbc_coupling.esm. '
              'Expected: the lbc, lbc_q and lbc_rk dumps of step 1 (r8 consistent build, ctessum-claude/WRF acff585b) at sample '
              'points on rings 1-5, the corners and an interior point, levels 1, 17 and 40: relax_bdy_dry\'s t_save, ph_save and '
              'mu_tend increment, relax_bdy_scalar\'s q_v increment, and spec_bdy_dry\'s specified-ring tendencies of U, V, theta, '
              'phi and mu (0 off the ring). The momentum relaxation is not asserted here: it needs the coupled ru, rv, which the '
              'host forms. Values from tools/fill_wrf_real_input_tests.py.',
              dict(models, Check={}), [('step1', ('WRF big step 1 (t = 0, dtbc 180 s).', 0.0), probes)],
              coupling=coupling, extra_vars=xv, extra_eqs=xe)
    p = os.path.join(ROOT, 'couplings', 'wrf_real_lbc_conus36.esm')
    doc = json.load(open(p))
    doc['metaparameters'] = {k: {'type': 'integer', 'default': v, 'description': f'{k} of the coarse-CONUS grid'}
                             for k, v in doc_index['metaparameters'].items()}
    doc['index_sets'] = {'x': {'kind': 'interval', 'size': 'NX'}, 'y': {'kind': 'interval', 'size': 'NY'}}
    json.dump(doc, open(p, 'w'), indent=1)


if __name__ == '__main__':
    input_doc()
    lbc_doc()
