#!/usr/bin/env python3
"""Fill the inline tests of the diff_opt 2 / km_opt 2 components of components/atmospheric_dynamics/wrf_arw_3d
(deformation, moist_brunt_vaisala, tke_eddy_viscosity, tke_budget, stress_diffusion, scalar_stress_diffusion) from r8
WRF 'tke3d' dumps.

usage: fill_wrf_tke_tests.py [<data-dir>] [<component file> ...]

<data-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_tke. Its runs/<case>/dumps hold the
tke3d_in / tke3d_km / tke3d_rhs / tke3d_diff dumps of the ctessum-claude/WRF fork (branch earthsciml-instrumented,
6c8bbd32; data/eqwefic/notes/arw_tke_3d.md): first_rk_step_part2's diff_opt 2 block, the inputs, the metrics,
deformation, N^2 and K after calculate_km_kh and phy_bc, the per-term TKE sources of tke_rhs, and the increments of
horizontal_diffusion_2 and vertical_diffusion_2. This only extracts numbers; the equations are hand-written and tests
are replaced by id.
"""
import json
import os
import sys

import numpy as np

DATA = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].endswith('.esm') else \
    '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_tke'
ONLY = [a for a in sys.argv[1:] if a.endswith('.esm')]
HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.join(HERE, '..', 'components', 'atmospheric_dynamics', 'wrf_arw_3d')
REL = 1e-9
NX, NY, NL = 10, 9, 8
BUILD = ('WRF 4.8 r8 build (gfortran -fdefault-real-8; code/.build-cache/wrf-r8-tke-consist, ctessum-claude/WRF '
         'earthsciml-instrumented 6c8bbd32, which carries the B42 and N130 consistency lines of the split 3-D '
         'reference runs; neither touches the diff_opt 2 routines)')
CASES = {
    'hillrot': ('tke_hillrot_consist',
                'em_quarter_ss (warm bubble in a sheared sounding, qv only: mp_physics 0) over an isolated 3-D bell-shaped '
                'hill (ESM_IDEAL_HILL=500, 10 to 500 m) with smooth NON-UNIFORM map factors and a rotating frame '
                '(ESM_IDEAL_ROT: m from 0.95 to 1.05), open x and y, NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, diff_opt 2, '
                'km_opt 2 (c_k 0.15, mix_upper_bound 0.1, mix_isotropic 0, mix_full_fields), bl_pbl_physics 0, '
                'sf_sfclay_physics 0 (u* = hfx = qfx = 0), isfflx 1, damp_opt 2', [1, 30, 60]),
    'mp6': ('tke_mp6_consist',
            'em_quarter_ss with WSM6 (mp_physics 6: qv, qc, qr, qi, qs, qg), flat, open x and y, NX 10, NY 9, NLEV 8, '
            'dx 2 km, dt 12 s, diff_opt 2, km_opt 2 as hillrot, every map factor 1', [30, 60]),
}
CALL_DESC = lambda c: f'big step {c} (first_rk_step_part2, RK stage 1)'  # noqa: E731
SHAPE = {'t': ('x', 'y', 'lev'), 'u': ('x_stag', 'y', 'lev'), 'v': ('x', 'y_stag', 'lev'), 'w': ('x', 'y', 'lev_nodes'),
         'e': ('x_stag', 'y_stag', 'lev'), 'uw': ('x_stag', 'y', 'lev_nodes'), 'vw': ('x', 'y_stag', 'lev_nodes')}
DIMS = {'t': (NX, NL, NY), 'u': (NX + 1, NL, NY), 'v': (NX, NL, NY + 1), 'w': (NX, NL + 1, NY),
        'e': (NX + 1, NL, NY + 1), 'uw': (NX + 1, NL + 1, NY), 'vw': (NX, NL + 1, NY + 1)}
CACHE = {}


def load(run, name, call):
    key = (run, name, call)
    if key not in CACHE:
        v = json.load(open(f'{DATA}/runs/{run}/dumps/esm_dump_{name}_{call}.json'))['vars']
        CACHE[key] = v
    v = CACHE[key]

    def A(k):
        x = v[k]
        d = x['data']
        if isinstance(d, list) and d and isinstance(d[0], bool):
            return bool(d[0])
        a = np.array(d, dtype=float)
        return a.reshape(x['shape'], order='F') if x['shape'] else a.ravel()[0]
    return A


def trim(a, s):
    ni, nk, nj = DIMS[s]
    return np.asarray(a)[:ni, :nk, :nj]


def jl(a):
    """Fortran (i, k, j) -> nested [i][j][k]; 2-D (i, j) and 1-D pass through."""
    a = np.asarray(a, dtype=float)
    return (np.transpose(a, (0, 2, 1)) if a.ndim == 3 else a).tolist()


def ring0(a, s):
    """Zero the edge ring of an open boundary on shape s (Fortran (i, k, j) order)."""
    a = np.array(a, dtype=float)
    a[0] = 0.0
    a[-1] = 0.0
    a[:, :, 0] = 0.0
    a[:, :, -1] = 0.0
    return a


def check(model, var, s, ref, floor):
    sh = SHAPE[s]
    idx = ['i', 'j', 'k']
    tol = REL * max(float(np.abs(ref).max()), floor)
    return {'variable': f'{model}.{var}', 'time': 0.0, 'reduce': 'Linf_error', 'expected': 0.0,
            'tolerance': {'abs': tol, 'rel': 0.0},
            'reference': {'op': 'faq', 'output_idx': idx, 'args': [], 'ranges': {n: {'from': x} for n, x in zip(idx, sh)},
                          'expr': {'op': 'index', 'args': [{'op': 'const', 'args': [], 'value': jl(ref)}, *idx]}}}


def grid(m, I):
    """the geometry overrides every component shares"""
    g = float(I('g'))
    dnw, dn = I('dnw'), I('dn')
    cfn1 = -0.5 * dnw[NL - 1] / dn[NL - 1]
    ov = {f'{m}.z_w': jl(trim((I('phb') + I('ph_2')) / g, 'w'))}
    for k in ('msftx', 'msfty', 'msfux', 'msfuy', 'msfvx', 'msfvy'):
        ov[f'{m}.{k}'] = jl(I(k))
    ov.update({f'{m}.rdnw': jl(I('rdnw')[:NL]), f'{m}.rdn': jl(I('rdn')), f'{m}.fnm': jl(I('fnm')),
               f'{m}.fnp': jl(I('fnp')), f'{m}.rdx': float(I('rdx')), f'{m}.rdy': float(I('rdy')),
               f'{m}.cf1': float(I('cf1')), f'{m}.cf2': float(I('cf2')), f'{m}.cf3': float(I('cf3')),
               f'{m}.cfn': 1.0 - cfn1, f'{m}.cfn1': cfn1})
    return ov


def moist(I, im):
    nm = int(I('num_moist'))
    return trim(I(f'moist_{im}'), 't') if im <= nm else np.zeros(DIMS['t'])


def run_max(run, calls, name, key, s, edge0=False):
    m = 0.0
    for c in calls:
        a = trim(load(run, name, c)(key), s)
        m = max(m, float(np.abs(ring0(a, s) if edge0 else a).max()))
    return m


# --------------------------------------------------------------------------- components
def deformation(run, call, calls):
    m = 'WRFDeformation'
    I, K = load(run, 'tke3d_in', call), load(run, 'tke3d_km', call)
    ov = grid(m, I)
    ov.update({f'{m}.u': jl(I('u_2')), f'{m}.v': jl(I('v_2')), f'{m}.w': jl(I('w_2'))})
    asserts = []
    for var, key, s in [('D11', 'defor11', 't'), ('D22', 'defor22', 't'), ('D33', 'defor33', 't'), ('div', 'div', 't'),
                        ('D12', 'defor12', 'e'), ('D13', 'defor13', 'uw'), ('D23', 'defor23', 'vw')]:
        ref = ring0(trim(K(key), s), s)
        asserts.append(check(m, var, s, ref, run_max(run, calls, 'tke3d_km', key, s, True)))
    what = ('cal_deform_and_div (sfs_opt 0): defor11, defor22, defor33, div at the mass points, defor12 at the corners, '
            'defor13 and defor23 at the u-w and v-w points, as dumped after calculate_km_kh and phy_bc, with the edge ring '
            'of the open boundary zeroed (the component carries the deformation on the interior points only; WRF '
            'evaluates or copies it there, and every stress formed from it is multiplied by K = 0)')
    return [('', ov, asserts, what)]


def brunt(run, call, calls):
    m = 'WRFMoistBruntVaisala'
    I, K = load(run, 'tke3d_in', call), load(run, 'tke3d_km', call)
    g = float(I('g'))
    ov = {f'{m}.theta': jl(I('th_phy')), f'{m}.T': jl(I('t_phy')), f'{m}.p': jl(I('p_phy')),
          f'{m}.qv': jl(moist(I, int(I('p_qv')))), f'{m}.qc': jl(moist(I, 3)), f'{m}.qi': jl(moist(I, 5)),
          f'{m}.t8w': jl(I('t8w')), f'{m}.p8w': jl(I('p8w')), f'{m}.z_w': jl(trim((I('phb') + I('ph_2')) / g, 'w')),
          f'{m}.cf1': float(I('cf1')), f'{m}.cf2': float(I('cf2')), f'{m}.cf3': float(I('cf3'))}
    asserts = [check(m, 'bn2', 't', trim(K('bn2'), 't'), run_max(run, calls, 'tke3d_km', 'bn2', 't'))]
    what = 'calculate_N2: BN2 as dumped after calculate_km_kh (0 on the edge ring, which calculate_N2 leaves untouched)'
    return [('', ov, asserts, what)]


def eddy(run, call, calls):
    m = 'WRFTKEEddyViscosity'
    I, K = load(run, 'tke3d_in', call), load(run, 'tke3d_km', call)
    g = float(I('g'))
    ov = {f'{m}.theta': jl(I('th_phy')), f'{m}.tke': jl(trim(K('tke_2'), 't')), f'{m}.t8w': jl(I('t8w')),
          f'{m}.p8w': jl(I('p8w')), f'{m}.z_w': jl(trim((I('phb') + I('ph_2')) / g, 'w')),
          f'{m}.msftx': jl(I('msftx')), f'{m}.msfty': jl(I('msfty')), f'{m}.dx': float(I('dx')),
          f'{m}.dy': float(I('dy')), f'{m}.dt': float(I('dt')), f'{m}.c_k': float(I('c_k')),
          f'{m}.mix_upper_bound': float(I('mix_upper_bound'))}
    asserts = [check(m, k, 't', trim(K(k), 't'), run_max(run, calls, 'tke3d_km', k, 't'))
               for k in ('xkmh', 'xkmv', 'xkhh', 'xkhv')]
    what = ('calculate_km_kh -> tke_km (km_opt 2, mix_isotropic 0; tke_seed 0 since isfflx = 1): xkmh, xkmv, xkhh and '
            'xkhv as dumped after phy_bc (0 on the edge ring)')
    return [('', ov, asserts, what)]


def budget(run, call, calls):
    m = 'WRFTKEBudget'
    I, K, R = load(run, 'tke3d_in', call), load(run, 'tke3d_km', call), load(run, 'tke3d_rhs', call)
    g = float(I('g'))
    ov = {f'{m}.tke': jl(trim(K('tke_2'), 't')), f'{m}.theta': jl(I('th_phy')),
          f'{m}.qv': jl(moist(I, int(I('p_qv')))), f'{m}.rho': jl(trim(K('rho'), 't')), f'{m}.u': jl(I('u_2')),
          f'{m}.v': jl(I('v_2')), f'{m}.mut': jl(I('mut')), f'{m}.c1h': jl(I('c1h')[:NL]),
          f'{m}.c2h': jl(I('c2h')[:NL]), f'{m}.hfx': jl(I('hfx')), f'{m}.ust': jl(I('ustm')),
          f'{m}.z_w': jl(trim((I('phb') + I('ph_2')) / g, 'w')), f'{m}.msftx': jl(I('msftx')),
          f'{m}.msfty': jl(I('msfty')), f'{m}.dx': float(I('dx')), f'{m}.dy': float(I('dy')),
          f'{m}.dt': float(I('dt')), f'{m}.c_k': float(I('c_k'))}
    for var, key, s in [('D11', 'defor11', 't'), ('D22', 'defor22', 't'), ('D33', 'defor33', 't'),
                        ('D12', 'defor12', 'e'), ('D13', 'defor13', 'uw'), ('D23', 'defor23', 'vw'),
                        ('xkmh', 'xkmh', 't'), ('xkmv', 'xkmv', 't'), ('xkhv', 'xkhv', 't'), ('bn2', 'bn2', 't')]:
        ov[f'{m}.{var}'] = jl(trim(K(key), s))
    asserts = []
    for var, key in [('shear', 'shear'), ('buoyancy', 'buoyancy'), ('dissip', 'dissip'), ('limiter', 'limiter')]:
        asserts.append(check(m, var, 't', R(key), run_max(run, calls, 'tke3d_rhs', key, 't')))
    tend = R('tke_tend_out') - R('tke_tend_in')
    tmax = max(float(np.abs(load(run, 'tke3d_rhs', c)('tke_tend_out') - load(run, 'tke3d_rhs', c)('tke_tend_in')).max())
               for c in calls)
    asserts.append(check(m, 'tke_tend', 't', tend, tmax))
    what = ('tke_rhs (km_opt 2): the dumped increments of tke_tendf over tke_shear, tke_buoyancy, tke_dissip and the '
            'lower limit, and tke_tendf after minus before the routine; inputs the deformation, K and BN2 as dumped after '
            'calculate_km_kh and phy_bc')
    return [('', ov, asserts, what)]


def stress(run, call, calls):
    m = 'WRFStressDiffusion'
    I, K, Dd = load(run, 'tke3d_in', call), load(run, 'tke3d_km', call), load(run, 'tke3d_diff', call)
    ov = grid(m, I)
    ov.update({f'{m}.rho': jl(trim(K('rho'), 't')), f'{m}.u': jl(I('u_2')), f'{m}.v': jl(I('v_2')),
               f'{m}.ust': jl(I('ustm')), f'{m}.xkmh': jl(trim(K('xkmh'), 't')), f'{m}.xkmv': jl(trim(K('xkmv'), 't'))})
    for var, key, s in [('D11', 'defor11', 't'), ('D22', 'defor22', 't'), ('D33', 'defor33', 't'),
                        ('D12', 'defor12', 'e'), ('D13', 'defor13', 'uw'), ('D23', 'defor23', 'vw')]:
        ov[f'{m}.{var}'] = jl(trim(K(key), s))
    asserts = []
    for var, key, s in [('hdiff_u', 'h_ru', 'u'), ('hdiff_v', 'h_rv', 'v'), ('hdiff_w', 'h_rw', 'w'),
                        ('vdiff_u', 'v_ru', 'u'), ('vdiff_v', 'v_rv', 'v'), ('vdiff_w', 'v_rw', 'w')]:
        asserts.append(check(m, var, s, trim(Dd(key), s), run_max(run, calls, 'tke3d_diff', key, s)))
    what = ('horizontal_diffusion_2 (u, v, w) and vertical_diffusion_2 (u, v, w with the surface stress, here 0), the '
            'dumped ru/rv/rw_tendf after minus before each routine; inputs the deformation and K as dumped after '
            'calculate_km_kh and phy_bc')
    return [('', ov, asserts, what)]


def scalar(run, call, calls):
    m = 'WRFScalarStressDiffusion'
    I, K, Dd = load(run, 'tke3d_in', call), load(run, 'tke3d_km', call), load(run, 'tke3d_diff', call)
    base = grid(m, I)
    base[f'{m}.rho'] = jl(trim(K('rho'), 't'))
    xkhh, xkhv, xkmh, xkmv = (trim(K(k), 't') for k in ('xkhh', 'xkhv', 'xkmh', 'xkmv'))
    out = []
    items = [('theta', I('t_2'), xkhh, xkhv, 'h_t', 'v_t', 'theta_m - t0 (WRF t_2; mix_full_fields), with xkhh and xkhv'),
             ('tke', trim(K('tke_2'), 't'), 2 * xkmh, 2 * xkmv, 'h_tke', 'v_tke',
              'the TKE (tke_2) with 2 xkmh and 2 xkmv, horizontal_diffusion_s and vertical_diffusion_s\'s doubling')]
    names = {2: 'qv', 3: 'qc', 4: 'qr', 5: 'qi', 6: 'qs', 7: 'qg'}
    for im in range(int(I('param_first_scalar')), int(I('num_moist')) + 1):
        items.append((names[im], I(f'moist_{im}'), xkhh, xkhv, f'h_moist_{im}', f'v_moist_{im}',
                      f'moist({im}) = {names[im]} with xkhh and xkhv'))
    for tag, f, kh, kv, hk, vk, desc in items:
        ov = dict(base)
        ov.update({f'{m}.f': jl(trim(f, 't')), f'{m}.kh': jl(kh), f'{m}.kv': jl(kv)})
        asserts = [check(m, 'hdiff', 't', trim(Dd(hk), 't'), run_max(run, calls, 'tke3d_diff', hk, 't')),
                   check(m, 'vdiff', 't', trim(Dd(vk), 't'), run_max(run, calls, 'tke3d_diff', vk, 't'))]
        what = (f'horizontal_diffusion_s and vertical_diffusion_s of {desc}: the dumped tendf increment of each '
                f'(the surface flux is 0: hfx = qfx = 0)')
        out.append((f'_{tag}', ov, asserts, what))
    return out


RULES = (['rules/' + r for r in ['wrf_diff_x_open', 'wrf_diff_y_open', 'wrf_diff_x_v_open', 'wrf_diff_y_u_open',
                                 'wrf_diff_x_w_open', 'wrf_diff_y_w_open', 'wrf_div_x', 'wrf_div_y', 'wrf_div_x_v',
                                 'wrf_div_y_u', 'wrf_div_x_w', 'wrf_div_y_w', 'wrf_diff_lev', 'wrf_diff_lev_u',
                                 'wrf_diff_lev_v', 'wrf_diff_lev_nodes', 'wrf_diff_lev_nodes_u', 'wrf_diff_lev_nodes_v']]
         + ['stencils/' + s for s in ['wrf_avg_x_open', 'wrf_avg_y_open', 'wrf_avg_x_u', 'wrf_avg_y_v',
                                      'wrf_avg_x_v_open', 'wrf_avg_y_u_open', 'wrf_avg_x_w_open', 'wrf_avg_y_w_open',
                                      'wrf_avg_x_2d_open', 'wrf_avg_y_2d_open', 'wrf_avg_x_v_2d_open',
                                      'wrf_avg_y_u_2d_open', 'wrf_avg_lev', 'wrf_avg_lev_u', 'wrf_avg_lev_v',
                                      'wrf_avg_x_uw', 'wrf_avg_y_vw', 'wrf_avg_x_e', 'wrf_avg_y_e', 'wrf_interp_lev',
                                      'wrf_interp_lev_lid_mass', 'wrf_interp_lev_lid_u', 'wrf_interp_lev_lid_v']]
         + [f'stencils/wrf_interior_{a}{t}_open' for a in 'xy' for t in ('', '_u', '_v', '_w', '_e', '_uw', '_vw')])

COMPONENTS = {'deformation.esm': ('WRFDeformation', deformation, 'def'),
              'moist_brunt_vaisala.esm': ('WRFMoistBruntVaisala', brunt, 'n2'),
              'tke_eddy_viscosity.esm': ('WRFTKEEddyViscosity', eddy, 'km'),
              'tke_budget.esm': ('WRFTKEBudget', budget, 'tke'),
              'stress_diffusion.esm': ('WRFStressDiffusion', stress, 'sdiff'),
              'scalar_stress_diffusion.esm': ('WRFScalarStressDiffusion', scalar, 'qdiff')}


def main():
    for fname, (model, fn, prefix) in COMPONENTS.items():
        if ONLY and fname not in ONLY:
            continue
        path = os.path.join(COMP, fname)
        doc = json.load(open(path))
        mm = doc['models'][model]
        tests = {}
        for case, (run, cdesc, calls) in CASES.items():
            for call in calls:
                for suffix, ov, asserts, what in fn(run, call, calls):
                    tid = f'{prefix}_{case}_step{call}{suffix}'
                    tests[tid] = {
                        'id': tid,
                        'description': (f'Reference: {BUILD}, {cdesc}; the tke3d dumps of {CALL_DESC(call)}: {what}. '
                                        'Lateral rules injected: grids/wrf_arw_c open along x and y. Each assertion is '
                                        'the Linf error over the whole field, bounded by 1e-9 times the larger of the '
                                        'field\'s largest |WRF value| at this step and over the steps this case asserts. '
                                        'Filled by tools/fill_wrf_tke_tests.py.'),
                        'time_span': {'start': 0.0, 'end': 0.0},
                        'operator_imports': [{'ref': f'${{ESD_ROOT}}/grids/wrf_arw_c/{r}.esm',
                                              'bindings': {'NX': NX, 'NY': NY, 'NLEV': NL}} for r in RULES],
                        'parameter_overrides': ov, 'assertions': asserts}
        mm['tests'] = list(tests.values())
        with open(path, 'w') as f:
            json.dump(doc, f, indent=1)
            f.write('\n')
        print(fname, len(mm['tests']), 'tests', sum(len(t['assertions']) for t in mm['tests']), 'assertions')


if __name__ == '__main__':
    main()
