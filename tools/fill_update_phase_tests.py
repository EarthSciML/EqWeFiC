#!/usr/bin/env python3
"""Fill the tests of ASTEM's post-sub-step phase update in aerosol_phase_state.esm (path_update, path_held).

    tools/fill_update_phase_tests.py

Writes only its own tests (ids prefixed 'upd_'); every other test of the document is kept as it is.

Source: the ASTEM tape of WRF-Chem chem_opt = 170 model step 364 (data/eqwefic/chem170_full/mosaic/astem_ph363.tape.gz,
instrumented module_mosaic_therm.F of /scratch/ctessum/wrf-hcl/wrf-chem170), per ASTEM sub-step and section:
  PH2  the section after ASTEM_semi_volatiles' form_electrolytes(jtotal), the state the phase update sees: the
       hysteresis leg jhyst_leg, the total ions and the total electrolytes (layout as in
       tools/fill_substep_form_electrolytes_tests.py)
  PUX  ASTEM_update_phase_eqblm's X_T and the ambient water activity aH2O
  PUB  its branch: 1 no salt above ptol_mol_astem (all solid), 2 below the mutual deliquescence humidity (all solid;
       with the salt code jdum and MDRH), 3 on to MESA_PTC (the excess-sulfate domain, or above the MDRH)
  PH3  the section after the update (its jaerosolstate)
Sections on the upper hysteresis leg get no PUX/PUB: ASTEM_semi_volatiles calls do_full_deliquescence for them.
The temperature and relative humidity of each level are the step's (dump esm_dump_mosaic_364.json, ps_t_k and
ps_rh_pc; the tape's aH2O is ps_rh_pc times binary32 0.01 on every record).
"""
import gzip
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = Path('/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic')
PH_TAPE = DATA / 'chem170_full/mosaic/astem_ph363.tape.gz'
DUMP = DATA / 'dumps/chem170_full_mosaic/esm_dump_mosaic_364.json'
PS = ROOT / 'components/aerosol/mosaic/aerosol_phase_state.esm'
MODEL = 'MosaicAerosolPhaseState'
EXACT = {'rel': 0.0, 'abs': 0.0}
# ions of a PH record: so4 no3 cl nh4 msa co3 na ca oin -> MOSAIC aer indices (module_mosaic_init_aerpar.F)
AER_OF_ION = [1, 2, 3, 4, 5, 107, 108, 109, 110]
BRANCH_PATH = {1: 4.0, 2: 5.0}          # PUB branch 3 goes on to MESA_PTC: path 6


def ph(v):
    return dict(state=int(v[0]), jphase=int(v[1]), jhyst=int(v[2]), ions_t=v[42:51], E_t=v[95:117])


def load():
    R = {}
    with gzip.open(PH_TAPE, 'rt') as f:
        for line in f:
            q = line.split()
            if q[0] in ('PH2', 'PH3', 'PUX', 'PUB'):
                st, lev, sub, b = map(int, q[1:5])
                v = [float(x) for x in q[5:]]
                R[(q[0], lev, sub, b)] = ph(v) if q[0] in ('PH2', 'PH3') else v
    return R


def pick(keys, n):
    """n records spread over the list (keys sorted by level)."""
    keys = sorted(keys)
    if len(keys) <= n:
        return keys
    return [keys[round(i * (len(keys) - 1) / (n - 1))] for i in range(n)]


def main():
    R = load()
    dv = json.loads(DUMP.read_text())['vars']
    rh = dv['ps_rh_pc']['data']
    tk = dv['ps_t_k']['data']
    groups = {'b2': [], 'b3_xt': [], 'b3_mesa': [], 'upper': []}
    for (t, lev, sub, b), v in R.items():
        if t != 'PH2':
            continue
        if v['jhyst'] == 1:
            assert ('PUB', lev, sub, b) not in R
            groups['upper'].append((lev, sub, b))
            continue
        br = int(R[('PUB', lev, sub, b)][0])
        xt = R[('PUX', lev, sub, b)][0]
        if br == 3:
            groups['b3_xt' if 0.0 < xt < 1.0 else 'b3_mesa'].append((lev, sub, b))
        else:
            groups['b%d' % br].append((lev, sub, b))
    assert not any(int(v[0]) == 1 for k, v in R.items() if k[0] == 'PUB'), 'the step-364 tape has no no-salt branch'
    sel = {'b2': pick(groups['b2'], 8), 'b3_xt': pick(groups['b3_xt'], 6), 'b3_mesa': pick(groups['b3_mesa'], 8),
           'upper': pick(groups['upper'], 6)}
    what = {'b2': 'below the mutual deliquescence humidity at the ambient water activity: all solid (path 5)',
            'b3_xt': 'in the excess-sulfate domain 0 < X_T < 1: on to MESA_PTC (path 6) whatever the humidity',
            'b3_mesa': 'a salt mixture at or above its mutual deliquescence humidity: on to MESA_PTC (path 6)',
            'upper': 'on the stored upper hysteresis leg: do_full_deliquescence, all liquid (path 2)'}
    tests = []
    for g, keys in sel.items():
        for lev, sub, b in keys:
            p2 = R[('PH2', lev, sub, b)]
            p3 = R[('PH3', lev, sub, b)]
            aer = [0.0] * 112
            for i, a in enumerate(AER_OF_ION):
                aer[a - 1] = p2['ions_t'][i]
            aw0 = rh[lev - 1] * 0.009999999776482582
            over = {'rh_pc': rh[lev - 1], 't_k': tk[lev - 1], 'num': 1.0, 'aer_t': [[aer]], 'elec': [[list(p2['E_t'])]],
                    'water_hyst': 0.0, 'ah2o_a': aw0, 'jhyst_stored': [[float(p2['jhyst'])]]}
            A = []
            c = {'lev': 1, 'bin': 1}
            if g == 'upper':
                exp = 2.0
                assert p3['state'] == 2
            else:
                pux, pub = R[('PUX', lev, sub, b)], R[('PUB', lev, sub, b)]
                exp = BRANCH_PATH.get(int(pub[0]), 6.0)
                assert abs(pux[1] - aw0) <= 1e-15 * aw0, (lev, pux[1], aw0)
                A.append({'variable': 'x_t', 'time': 0.0, 'expected': pux[0], 'tolerance': {'rel': 1e-12, 'abs': 0.0},
                          'coords': c})
                if int(pub[0]) == 2:
                    A.append({'variable': 'salt_code', 'time': 0.0, 'expected': pub[1], 'tolerance': EXACT, 'coords': c})
                    A.append({'variable': 'mdrh', 'time': 0.0, 'expected': pub[2], 'tolerance': {'rel': 1e-6, 'abs': 0.0},
                              'coords': c})
                if exp != 6.0:
                    assert p3['state'] == 1
            A.insert(0, {'variable': 'path_update', 'time': 0.0, 'expected': exp, 'tolerance': EXACT, 'coords': c})
            A.append({'variable': 'path_release', 'time': 0.0, 'expected': 0.0, 'tolerance': EXACT, 'coords': c})
            # holding the update's branch: path follows it, and the state is the update's
            over_h = dict(over, path_held=[[exp]], mesa_state=[[float(p3['state'])]])
            tests.append({
                'id': f'upd_{g}_k{lev:02d}_sub{sub}_b{b}',
                'description': (
                    f"ASTEM's post-sub-step phase update, model step 364, level {lev}, sub-step {sub}, section {b}: "
                    f"{what[g]}. Input the tape's PH2 record (after form_electrolytes(jtotal): total ions and "
                    f"electrolytes, the stored hysteresis leg jhyst_leg = {p2['jhyst']}) with the level's temperature "
                    f"and relative humidity; asserted: path_update against WRF-Chem's branch (PUB record; upper leg: "
                    f"no PUB, PH3 all liquid), and X_T, the salt code and MDRH against PUX/PUB where WRF-Chem forms "
                    f"them. Source: data/eqwefic/chem170_full/mosaic/astem_ph363.tape.gz, tools/fill_update_phase_tests.py."),
                'time_span': {'start': 0.0, 'end': 0.0}, 'parameter_overrides': over, 'assertions': A})
            if g in ('b2', 'upper') and keys.index((lev, sub, b)) < 2:
                tests.append({
                    'id': f'upd_held_{g}_k{lev:02d}_sub{sub}_b{b}',
                    'description': (
                        f"The same state as upd_{g}_k{lev:02d}_sub{sub}_b{b}, with the update's branch held "
                        f"(path_held = {exp:.0f}): path is the held branch and the phase state follows it "
                        f"(PH3 jaerosolstate {p3['state']}), whatever aerosol_phase_state's own branch here."),
                    'time_span': {'start': 0.0, 'end': 0.0}, 'parameter_overrides': over_h,
                    'assertions': [
                        {'variable': 'path', 'time': 0.0, 'expected': exp, 'tolerance': EXACT, 'coords': c},
                        {'variable': 'state', 'time': 0.0, 'expected': float(p3['state']), 'tolerance': EXACT,
                         'coords': c}]})
    s = PS.read_text()
    doc = json.loads(s)
    m = doc['models'][MODEL]
    m['tests'] = [t for t in m['tests'] if not t['id'].startswith('upd_')] + tests
    ind = 1 if s.startswith('{\n "') else 2
    PS.write_text(json.dumps(doc, indent=ind, ensure_ascii=s.isascii()) + ('\n' if s.endswith('\n') else ''))
    print(f'wrote {len(tests)} tests ({sum(len(t["assertions"]) for t in tests)} assertions) into {PS.relative_to(ROOT)}')


if __name__ == '__main__':
    main()
