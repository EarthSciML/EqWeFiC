#!/usr/bin/env python3
"""Fill the tests of MOSAIC's per-sub-step form_electrolytes and of ASTEM's solid-evaporation cap.

    tools/fill_substep_form_electrolytes_tests.py

Writes only its own tests (ids prefixed 'fe_' and 'cap_'); every other test of the two documents is
kept as it is:
  components/aerosol/mosaic/conform_electrolytes.esm   'fe_*': conform_electrolytes with form_jp = 1, 2, 3,
      i.e. form_electrolytes(jsolid / jliquid / jtotal), against WRF's PH0 -> PH2 records
  couplings/mosaic_astem_rates.esm                    'cap_*': the solid-evaporation cap (vol_s, alpha_s,
      evap_max_s, flux_s_capped, daer) against ASTEM_calculate_dtmax's h_s_i_m formed from the FXO records
  couplings/eqatmchem_scm_aerosol.esm                 eqatmchem_scm_aerosol_step364_form_electrolytes: the map
      sources Aerosol.r_formed and gas_formed, and FormElec.form_jp, at the step-364 test state (built by
      tools/fill_eqatmchem_scm_aerosol_tests.py, which keeps this test) with ammonium and acids added

Sources (real(kind=8) values WRF held):
  PH tape   data/eqwefic/chem170_full/mosaic/astem_ph363.tape.gz: the ASTEM tape of WRF-Chem chem_opt = 170
            model step 364 (instrumented module_mosaic_therm.F of /scratch/ctessum/wrf-hcl/wrf-chem170) with,
            per ASTEM sub-step and section, PH0 (after the ASTEM update, before the clean-up of
            ASTEM_semi_volatiles) and PH2 (after form_electrolytes by jphase); layout in ph() below.
  ASTEM tape data/eqwefic/chem170_scm/mosaic_astem (astem.tape.gz, hand.tape), read with its astem_tape.py,
            as tools/fill_mosaic_astem_rates_tests.py reads it.
"""
import collections
import gzip
import importlib.util
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = Path('/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic')
PH_TAPE = DATA / 'chem170_full/mosaic/astem_ph363.tape.gz'
ASTEM_DIR = DATA / 'chem170_scm/mosaic_astem'
CONFORM = ROOT / 'components/aerosol/mosaic/conform_electrolytes.esm'
RATES = ROOT / 'couplings/mosaic_astem_rates.esm'
REL = 1e-9
PIN = {'rel': 0.0, 'abs': 0.0}
XT_SPLIT = 1.999899983406067          # binary32 1.9999
PER_CLASS = 2

# ---------------------------------------------------------------------------------------------
# form_electrolytes against the PH records


def ph(v):
    return dict(state=int(v[0]), jphase=int(v[1]), jhyst=int(v[2]), water=v[3], gas=v[4:9],
                aer_s=v[9:14], aer_l=v[14:19], aer_t=v[19:24],
                ions_s=v[24:33], ions_l=v[33:42], ions_t=v[42:51],
                E_s=v[51:73], E_l=v[73:95], E_t=v[95:117])


def load_ph():
    R = {}
    with gzip.open(PH_TAPE, 'rt') as f:
        for line in f:
            q = line.split(None, 5)
            if q[0] not in ('PH0', 'PH2'):
                continue
            st, lev, sub, b = map(int, q[1:5])
            R[(q[0], lev, sub, b)] = ph([float(x) for x in q[5].split()])
    return R


SP = [0, 1, 2, 3, 4, 6, 7]     # ions so4 no3 cl nh4 msa co3 na ca oin -> a_in so4 no3 cl nh4 msa na ca
STATE = {1: 'solid', 2: 'liquid', 3: 'mixed'}
JPN = {1: 'jsolid', 2: 'jliquid', 3: 'jtotal'}


def xt_of(i):
    so4, msa = max(0.0, i[0]), max(0.0, i[4])
    if so4 + msa > 0:
        return (max(0.0, i[3]) + max(0.0, i[6]) + 2 * max(0.0, i[7])) / (so4 + .5 * msa)
    return -1.0


def fe_test(R, lev, sub, b, jp):
    """form_electrolytes(jp) on one PH0 record: jp 1 (jsolid) or 3 (jtotal) on the totals
    (ions_s + ions_l, the section's whole amount, as the map applies it), 2 (jliquid) on the liquid
    ions alone (what ASTEM_semi_volatiles calls for a liquid or route-4 mixed section)."""
    p0, p2 = R[('PH0', lev, sub, b)], R[('PH2', lev, sub, b)]
    if jp == 2:
        ions, out_i, out_e = p0['ions_l'], p2['ions_l'], p2['E_l']
    else:
        ions, out_i, out_e = [x + y for x, y in zip(p0['ions_s'], p0['ions_l'])], p2['ions_t'], p2['E_t']
    a_in = [ions[i] for i in SP]
    g_in = list(p0['gas'])
    xt = xt_of(ions)
    poor = xt >= XT_SPLIT or xt < 0
    dg = [p2['gas'][i] - g_in[i] for i in (1, 2, 3)]
    floor = 1e-12 * max([abs(x) for x in a_in + g_in] + [1e-300])
    tags = [f"{STATE[p0['state']]} section (jaerosolstate {p0['state']}), jphase {p0['jphase']}",
            'sulfate-poor' if poor else 'sulfate-rich']
    for x, n in zip(dg, ('HNO3', 'HCl', 'NH3')):
        if x > floor:
            tags.append(n + ' degassed')
    if out_e[17] > floor:
        tags.append('HNO3 kept')
    if out_e[18] > floor:
        tags.append('HCl kept')
    tol = {'rel': REL, 'abs': floor}
    c = {'lev': 1, 'bin': 1}
    A = []

    def put(var, val, t, **kw):
        A.append({'variable': var, 'coords': dict(c, **kw), 'time': 0.0, 'expected': float(val), 'tolerance': t})

    put('poor', 1.0 if poor else 0.0, PIN)
    put('keep_acids', 1.0 if jp > 1 else 0.0, PIN)
    put('x_t', xt, tol)
    for e in range(22):
        put('elec', out_e[e], tol, el=e + 1)
    for s, i in enumerate(SP):
        put('a', out_i[i], tol, sp=s + 1)
    put('co3', out_i[5], tol)
    for k in range(5):
        put('g', p2['gas'][k], tol, gas=k + 1)
    what = ('the liquid ions ions(:, jliquid), expected the liquid ions and electrolytes after the call'
            if jp == 2 else
            'the section totals (solid + liquid ions), expected the totals ions(:, jtotal) and electrolyte(:, jtotal) '
            'after the clean-up')
    desc = (f"Covers: form_jp = {jp} (form_electrolytes({JPN[jp]})); {'; '.join(tags)}. Source: instrumented "
            f"WRF-Chem chem_opt = 170 ASTEM tape (astem_ph363.tape.gz), model step 364, level {lev}, ASTEM "
            f"sub-step {sub}, section {b}: input the PH0 record (after the sub-step's ASTEM update, before "
            f"ASTEM_semi_volatiles' form_electrolytes), {what}; the gases as PH0 / PH2 hold them. "
            "real(kind=8); rel 1e-9 with an absolute floor of 1e-12 of the largest input amount; flags pinned.")
    return {'id': f'fe_jp{jp}_k{lev:02d}_sub{sub}_b{b}',
            'description': desc,
            'parameter_overrides': {'a_in': [[a_in]], 'g_in': [[g_in]], 'form_jp': [[float(jp)]]},
            'time_span': {'start': 0, 'end': 1},
            'assertions': A}, tuple(tags[:1] + tags[1:])


def spread(xs, n):
    if len(xs) <= n:
        return xs
    return [xs[round(i * (len(xs) - 1) / (n - 1))] for i in range(n)]


def conform_tests():
    R = load_ph()
    keys = sorted(k[1:] for k in R if k[0] == 'PH0')
    must = {(1, 1, 6), (1, 1, 7), (2, 1, 6), (2, 1, 7)}     # WRF's own ammonium overshoot (cation/sulfate > 2)
    tests, cls = [], collections.defaultdict(list)
    for lev, sub, b in keys:
        p0 = R[('PH0', lev, sub, b)]
        jp = 1 if p0['jphase'] == 1 else 3
        t, tags = fe_test(R, lev, sub, b, jp)
        if (lev, sub, b) in must:
            tests.append(t)
        else:
            cls[('tot',) + tags].append(t)
        if p0['jphase'] == 2:
            t, tags = fe_test(R, lev, sub, b, 2)
            cls[('liq',) + tags].append(t)
    for k, ts in sorted(cls.items()):
        tests += spread(ts, PER_CLASS)
    print('conform: classes', len(cls), 'tests', len(tests))
    for k, ts in sorted(cls.items()):
        print('  ', len(ts), k)
    return tests


# ---------------------------------------------------------------------------------------------
# the solid-evaporation cap against ASTEM_calculate_dtmax


def load_rates_tool():
    spec = importlib.util.spec_from_file_location('fr', ROOT / 'tools' / 'fill_mosaic_astem_rates_tests.py')
    fr = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fr)
    fr.ASTEM_DIR = ASTEM_DIR
    return fr


SEMI = ((1, 'hno3', 'no3', 2), (2, 'hcl', 'cl', 3), (3, 'nh3', 'nh4', 4))   # 0-based gas, gas, ion, gas axis


def wrf_cap(F):
    """ASTEM_calculate_dtmax (module_mosaic_therm.F 6170-6235): volatile_s, alpha and h_s_i_m of every
    bin whose solid flux is negative, from the FXO records F {bin: fx} of one sub-step."""
    out = {}
    for iv, gname, ion, gax in SEMI:
        vol = {}
        for b, f in F.items():
            E = f['E_s']
            vol[b] = {1: E[4], 3: E[4] + E[5], 2: (f['ions_s'][2] if f['idry_case3a'] else E[5])}[iv]
        ev = [b for b, f in F.items() if f['flux_s'][iv] < 0]
        n = len(ev)
        sv = sum(vol[b] for b in ev)
        avg = sum(vol[b] * F[b]['df_s'][iv] for b in ev) / sv if sv > 0 else 1.0
        for b in F:
            r = dict(vol=vol[b], n=n, avg=avg, flux=F[b]['flux_s'][iv] if F[b]['route'] == 1 else 0.0)
            if b in ev:
                al = min(abs(avg) / (vol[b] * n), 1.0) if vol[b] * n > 0 else 1.0
                if F[b]['idry_case3a']:
                    al = 1.0
                r.update(alpha=al, h=-al * vol[b] / F[b]['flux_s'][iv])
            out[(iv, b)] = r
    return out


def cap_asserts(fr, F, dt, scale=None):
    """Assertions of vol_s, n_evap_s, alpha_s, evap_max_s, flux_s_capped and daer at sub-step dt.
    scale {bin: factor} multiplies the volatile solid's expected amount (see the scaled hand test)."""
    W = wrf_cap(F)
    A = []

    def put(var, val, tol, **coords):
        A.append({'variable': f'{fr.MODEL}.{var}', 'time': 0.0, 'expected': float(val), 'tolerance': tol,
                  'coords': dict({'lev': 1}, **coords)})
    for iv, gname, ion, gax in SEMI:
        put('n_evap_s', W[(iv, next(iter(F)))]['n'], PIN, gas=gax)
        for b, f in F.items():
            r = W[(iv, b)]
            vt = {'rel': REL, 'abs': 1e-12 * max(abs(r['vol']), 1e-300)}
            put('vol_s', r['vol'], vt, bin=b, gas=gax)
            if 'h' not in r or f['route'] != 1:
                continue
            put('alpha_s', r['alpha'], {'rel': REL, 'abs': 0.0}, bin=b, gas=gax)
            put('evap_max_s', r['alpha'] * r['vol'], vt, bin=b, gas=gax)
            # WRF: h_flux_s = min(h_s_i_m, dtmax) flux_s over the sub-step, i.e. the rate below
            v = min(r['h'], dt) * r['flux'] / dt
            ft = {'rel': REL, 'abs': 1e-12 * max(abs(x) for x in f['flux_s'][1:4])}
            put('flux_s_capped', v, ft, bin=b, gas=gax)
            put(f'daer', v, ft, bin=b, gas=gax)
    return A, W


def first_dt(c):
    subs = c['subs']
    return (subs[1]['t_old'] if len(subs) > 1 else c['ain']['dtchem']) - subs[0]['t_old']


def cap_tests():
    fr = load_rates_tool()
    calls, hands = fr.load(ASTEM_DIR)
    usable = []
    for c in calls:
        sb = c['subs'][0]
        if not fr.clean(sb) or any(fr.bin_branch(c, sb, b)[1] for b in sb['fxo']):
            continue
        W = wrf_cap(sb['fxo'])
        if any('h' in r for r in W.values()):
            usable.append((c, sb))
    print('cap: clean first sub-steps with a solid evaporating', len(usable))
    tests = []
    pick = [u for u in usable if u[0]['step'] == 363 and u[0]['lev'] in (39, 45)]
    pick += [u for u in spread(usable, 3) if u not in pick]
    for c, sb in pick:
        base = fr.build_test('x', '', c, sb, sb['fxo'])
        dt = first_dt(c)
        A, W = cap_asserts(fr, sb['fxo'], dt)
        hmin = min(r['h'] for r in W.values() if 'h' in r)
        where = (f"ASTEM tape (real64), chem_opt = 170 column, model step {c['step'] + 1}, level {c['lev']}, "
                 f"first ASTEM sub-step (all bins at one state, as tools/fill_mosaic_astem_rates_tests.py's column "
                 f"tests)")
        for tag, d in (('wrf', dt), ('bind', 2.0 * hmin + dt)):
            if tag == 'bind':
                A, _ = cap_asserts(fr, sb['fxo'], d)
            t = dict(base)
            t['id'] = f"cap_{tag}_s{c['step']}_k{c['lev']}"
            t['parameter_overrides'] = dict(base['parameter_overrides'], **{f'{fr.MODEL}.dt_sub': d})
            t['assertions'] = A
            t['description'] = (
                f"The solid-evaporation cap at {where}, with the sub-step dt_sub = {d:.9g} s "
                + ("(WRF's own sub-step there, from the SVT times)" if tag == 'wrf' else
                   f"(twice the shortest h_s_i_m, {hmin:.6g} s, plus WRF's sub-step: every evaporating solid bin is capped)")
                + ". Expected, from the FXO records with ASTEM_calculate_dtmax's formulas (module_mosaic_therm.F "
                "6170-6235): volatile_s, the number of evaporating bins, alpha, alpha volatile_s and the applied "
                "rate min(h_s_i_m, dt) flux_s / dt (5952), which is also daer of the bin. rel 1e-9 (absolute floor "
                "1e-12 of the scale); counts and flags pinned.")
            tests.append(t)

    # hand: the all-solid bins whose evaporation h_s_i_m is shorter than a 60 s sub-step
    for hand, names, maker in hands:
        for c in hand:
            sb = c['subs'][0]
            name, why = names[c['lev']]
            lab, bad = fr.bin_branch(c, sb, 1)
            if bad or not lab.startswith('dry_'):
                continue
            W = wrf_cap(sb['fxo'])
            hs = [r['h'] for r in W.values() if 'h' in r]
            if not hs or (min(hs) >= 60.0 and name != 'dry_nh4no3'):
                continue
            base = fr.build_test('x', '', c, sb, {1: sb['fxo'][1]})
            A, _ = cap_asserts(fr, {1: sb['fxo'][1]}, 60.0)
            t = dict(base)
            if min(hs) >= 60.0:
                t = None       # only its alpha < 1 variant below
            else:
                t['id'] = f'cap_hand_{name}'
                t['parameter_overrides'] = dict(base['parameter_overrides'], **{f'{fr.MODEL}.dt_sub': 60.0})
                t['assertions'] = A
                t['description'] = (
                    f"The solid-evaporation cap on hand-specified bin '{name}' ({why}; chem170_scm/mosaic_astem/{maker}; "
                    "WRF's own compiled ASTEM), in bin 1 of an otherwise empty distribution, at a 60 s sub-step: "
                    f"h_s_i_m = {', '.join(f'{h:.4g}' for h in hs)} s, so the evaporation that binds is capped to "
                    "-alpha volatile_s / dt. Expected as in the column cap tests, from the FXO record with "
                    "ASTEM_calculate_dtmax's formulas. rel 1e-9.")
                tests.append(t)
            if name == 'dry_nh4no3':
                # alpha < 1: the same bin with 100 times its solid NH4NO3 (case 4a's flux does not depend on
                # the amount of the salt), so alpha = |df_gas_s| / volatile_s < 1
                fx = dict(sb['fxo'][1])
                E = list(fx['E_s'])
                E[4] *= 100.0
                fx['E_s'] = E
                A, W2 = cap_asserts(fr, {1: fx}, 60.0)
                assert any(r.get('alpha', 1.0) < 1.0 for r in W2.values())
                over = dict(base['parameter_overrides'])
                es = [list(x) for x in over[f'{fr.MODEL}.elec_s'][0]]
                es[0][4] *= 100.0
                over[f'{fr.MODEL}.elec_s'] = [es]
                over[f'{fr.MODEL}.dt_sub'] = 60.0
                # the fluxes stay the taped ones (asserted), so the scaling did not move the case
                A += [{'variable': f'{fr.MODEL}.flux_s', 'time': 0.0, 'expected': float(fx['flux_s'][iv]),
                       'tolerance': {'rel': REL, 'abs': 1e-12 * max(abs(x) for x in fx['flux_s'][1:4])},
                       'coords': {'lev': 1, 'bin': 1, 'gas': gax}} for iv, _, _, gax in SEMI]
                t = dict(base)
                t['id'] = 'cap_hand_dry_nh4no3_alpha'
                t['parameter_overrides'] = over
                t['assertions'] = A
                t['description'] = (
                    "alpha < 1 (no tape holds one: the column's evaporating solid bins are all case 3a, alpha = 1, "
                    "and the hand bins' |df_gas_s| exceeds their salt): hand-specified bin 'dry_nh4no3' "
                    "(chem170_scm/mosaic_astem/make_astem_hand.py; WRF's own compiled ASTEM) with its solid NH4NO3 "
                    "electrolyte multiplied by 100, which leaves case 4a's fluxes (asserted at the taped values) "
                    "unchanged, at a 60 s sub-step. Expected from the taped df_gas_s and flux_s with "
                    "ASTEM_calculate_dtmax's formulas: alpha = |avg_df_gas_s| / (volatile_s n) < 1, evap_max_s = "
                    "alpha volatile_s = |df_gas_s|, and the rate min(h_s_i_m, dt) flux_s / dt. rel 1e-9.")
                tests.append(t)
    print('cap: tests', len(tests))
    return tests


# ---------------------------------------------------------------------------------------------
# the map sources in couplings/eqatmchem_scm_aerosol.esm

AEROSOL = ROOT / 'couplings/eqatmchem_scm_aerosol.esm'
DUMPS = DATA / 'dumps/chem170_full_mosaic'
FE_TEST = 'eqatmchem_scm_aerosol_step364_form_electrolytes'
ION_OF_COMP = {1: 0, 2: 1, 3: 2, 4: 4, 5: 3, 6: 6, 7: 7}   # comp -> ions so4 no3 cl nh4 msa co3 na ca
ADD_NH4 = 0.08      # nmol/m3, WRF's own overshoot there at sub-step 1 is 0.00016-0.083 (PH0)
ADD_ACID = 0.01     # nmol/m3


def bin_states():
    st = {}
    with gzip.open(PH_TAPE, 'rt') as f:
        for line in f:
            q = line.split(None, 5)
            if q[0] == 'BIN':
                st[(int(q[2]), int(q[4]))] = int(float(q[5].split()[0]))
    return st


def aerosol_test():
    sys.path.insert(0, str(ROOT / 'tools'))
    import mosaic_form_electrolytes_ref as ref
    doc = json.loads(AEROSOL.read_text())
    t0 = next(t for t in doc['models']['Aerosol']['tests'] if t['id'] == 'eqatmchem_scm_aerosol_step364')
    cair = json.loads((DUMPS / 'esm_dump_mosaic_364.json').read_text())['vars']['cairclm']['data']
    conv1a = [float(x) * 1e6 * 1e9 for x in cair]
    st = bin_states()
    r = [[list(x) for x in lev] for lev in t0['initial_conditions']['Aerosol.r']]
    nlev, nbin = len(r), len(r[0])
    added = []
    for k in (1, 2):
        for b in (6, 7):
            r[k - 1][b - 1][4] += ADD_NH4 / conv1a[k - 1]
            added.append((k, b, 'NH4'))
    liq = [b for b in range(1, 6) if st[(1, b)] == 2]
    for b in liq:
        r[0][b - 1][1] += ADD_ACID / conv1a[0]
        r[0][b - 1][2] += ADD_ACID / conv1a[0]
    A = []
    for k in range(1, nlev + 1):
        for b in range(1, nbin + 1):
            A.append({'variable': 'FormElec.form_jp', 'time': 0.0, 'expected': 1.0 if st[(k, b)] == 1 else 3.0,
                      'tolerance': PIN, 'coords': {'lev': k, 'bin': b}})
    for k in (1, 2):
        dg = [0.0] * 5
        for b in range(1, nbin + 1):
            ions = [0.0] * 8
            for c, i in ION_OF_COMP.items():
                ions[i] = r[k - 1][b - 1][c - 1] * conv1a[k - 1]
            jp = 1 if st[(k, b)] == 1 else 3
            o, g, E, xt = ref.form_electrolytes(jp, ions, [0.0] * 5)
            dg = [x + y for x, y in zip(dg, g)]
            if (k, b) in {(1, 6), (1, 7), (2, 6), (2, 7)} or (k == 1 and b in liq):
                scale = max(abs(x) for x in ions)
                for c, i in ((2, 1), (3, 2), (5, 3)):
                    A.append({'variable': 'Aerosol.r_formed', 'time': 0.0, 'expected': o[i] / conv1a[k - 1],
                              'tolerance': {'rel': REL, 'abs': 1e-12 * scale / conv1a[k - 1]},
                              'coords': {'lev': k, 'bin': b, 'comp': c}})
        for gi in (2, 3, 4):
            A.append({'variable': 'Aerosol.gas_formed', 'time': 0.0, 'expected': dg[gi - 1],
                      'tolerance': {'rel': 1e-5, 'abs': 1e-12}, 'coords': {'lev': k, 'gas': gi}})
    ic = dict(t0['initial_conditions'])
    ic['Aerosol.r'] = r
    # the held sub-step phase form_jp reads (Aerosol.fe_jp): all solid where jaerosolstate is 1
    ic['Aerosol.phase_solid_sub'] = [[1.0 if st[(k, b)] == 1 else 0.0 for b in range(1, nbin + 1)]
                                     for k in range(1, nlev + 1)]
    desc = (
        f"The step-364 test state with {ADD_NH4} nmol/m3 of ammonium added to sections 6 and 7 of levels 1 and 2 (all solid "
        "there, jaerosolstate 1; WRF's own ASTEM sub-step 1 leaves 0.00016-0.083 nmol/m3 of ammonium beyond sulfate "
        f"neutralization in them, astem_ph363.tape.gz PH0) and {ADD_ACID} nmol/m3 of nitrate and of chloride added to the liquid "
        f"sections {', '.join(map(str, liq))} of level 1 (sulfate-rich). MOSAIC's per-sub-step form_electrolytes (map sources "
        "Aerosol.r_formed and gas_formed, the second mount FormElec): form_electrolytes(jsolid) on an all-solid section "
        "degasses the excess ammonium as NH3 (and any nitrate or chloride no salt takes), form_electrolytes(jtotal) on every other "
        "section keeps the added acids as dissolved HNO3 and HCl (conform_electrolytes, at MOSAIC's entry, would degas them). "
        "Asserted: FormElec.form_jp on every level and section against WRF's jaerosolstate at ASTEM's entry (BIN records of the "
        "same tape: 1 for all solid, 3 otherwise), exactly; r_formed's nitrate, chloride and ammonium on the changed sections and "
        "gas_formed of HNO3, HCl and NH3 on levels 1-2 against tools/mosaic_form_electrolytes_ref.py (a transcription of "
        "form_electrolytes that reproduces WRF's PH records to round-off) at this state, r_formed at rel 1e-9 (it does not "
        "depend on conv1a), gas_formed (nmol/m3) at rel 1e-5 (conv1a here is the dump's cairclm, the document's is formed from "
        "the meteorology). Aerosol.phase_solid_sub, the held sub-step phase form_jp reads, is set to 1 on the "
        "all-solid sections (jaerosolstate 1) and 0 elsewhere.")
    return {'id': FE_TEST, 'description': desc, 'time_span': t0['time_span'],
            'parameter_overrides': t0['parameter_overrides'], 'initial_conditions': ic, 'assertions': A}, doc


def write(path, model, tests, prefix):
    doc = json.loads(path.read_text())
    m = doc['models'][model]
    m['tests'] = [t for t in m.get('tests', []) if not t['id'].startswith(prefix)] + tests
    path.write_text(json.dumps(doc, indent=2) + '\n')
    print(f'{path.name}: {len(tests)} {prefix}* tests, {sum(len(t["assertions"]) for t in tests)} assertions')


def main():
    write(CONFORM, 'MosaicConformElectrolytes', conform_tests(), 'fe_')
    write(RATES, 'Tests', cap_tests(), 'cap_')
    t, doc = aerosol_test()
    m = doc['models']['Aerosol']
    m['tests'] = [x for x in m['tests'] if x['id'] != FE_TEST] + [t]
    AEROSOL.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + '\n')
    print(f'{AEROSOL.name}: {FE_TEST}, {len(t["assertions"])} assertions')


if __name__ == '__main__':
    main()
