#!/usr/bin/env python3
"""Fill the test of form_electrolytes after an ASTEM sub-step on sections integrated in both phases.

    tools/fill_mixed_reform_tests.py

Writes only couplings/eqatmchem_scm_aerosol.esm's test eqatmchem_scm_aerosol_step364_mixed_reform, built from the
state of eqatmchem_scm_aerosol_step364_form_electrolytes (tools/fill_substep_form_electrolytes_tests.py, which must
have run first) with chosen sections put on the mixed route.

WRF-Chem's ASTEM_semi_volatiles (module_mosaic_therm.F 5990-6016), for a section with jphase = jtotal (a mixed section
whose solid NH4NO3 / NH4Cl exchanges through ASTEM_flux_mix): form_electrolytes(jsolid) on aer(:, jsolid),
form_electrolytes(jliquid) on aer(:, jliquid), aer(:, jtotal) = their sum, form_electrolytes(jtotal); the sections are
walked in order with one gas store. The expected values come from tools/mosaic_form_electrolytes_ref.py, the
transcription of form_electrolytes checked against every PH0 -> PH2 record of the step-364 ASTEM tape. WRF never put a
section on this route over steps 364-413 of the chem_opt = 170 run (no jtotal on the tape), so the state is chosen:
on the chosen sections the solid phase (Aerosol.r_solid) holds SOLID_FRAC of every component of the section.
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'tools'))
import fill_substep_form_electrolytes_tests as fe  # noqa: E402
import mosaic_form_electrolytes_ref as ref  # noqa: E402

TEST = 'eqatmchem_scm_aerosol_step364_mixed_reform'
SOLID_FRAC = 0.5
REL = 1e-9
NSALT = 15


def main():
    doc = json.loads(fe.AEROSOL.read_text())
    a = doc['models']['Aerosol']
    t0 = next(t for t in a['tests'] if t['id'] == fe.FE_TEST)
    cair = json.loads((fe.DUMPS / 'esm_dump_mosaic_364.json').read_text())['vars']['cairclm']['data']
    conv1a = [float(x) * 1e6 * 1e9 for x in cair]
    st = fe.bin_states()
    ic = json.loads(json.dumps(t0['initial_conditions']))
    r = ic['Aerosol.r']
    nlev, nbin = len(r), len(r[0])
    solid_sub = ic['Aerosol.phase_solid_sub']
    # the mixed-route sections: the sections of levels 1 and 2 that are not all solid
    mixed = {(k, b) for k in (1, 2) for b in range(1, nbin + 1) if st[(k, b)] != 1}
    mix = [[1.0 if (k, b) in mixed else 0.0 for b in range(1, nbin + 1)] for k in range(1, nlev + 1)]
    ncomp = len(r[0][0])
    rs = [[[SOLID_FRAC * r[k - 1][b - 1][c] if (k, b) in mixed else 0.0 for c in range(ncomp)]
           for b in range(1, nbin + 1)] for k in range(1, nlev + 1)]
    ic['Aerosol.phase_mix_sub'] = mix
    ic['Aerosol.r_solid'] = rs

    def ions_of(arr, k, b):
        v = [0.0] * 8
        for c, i in fe.ION_OF_COMP.items():
            v[i] = arr[k - 1][b - 1][c - 1] * conv1a[k - 1]
        return v

    A = []
    for k in (1, 2):
        g = [0.0] * 5
        for b in range(1, nbin + 1):
            tot = ions_of(r, k, b)
            scale = max(abs(x) for x in tot) or 1.0
            if (k, b) in mixed:
                sol = ions_of(rs, k, b)
                liq = [x - y for x, y in zip(tot, sol)]
                o_s, g, E_s, _ = ref.form_electrolytes(ref.JS, sol, g)
                o_l, g, _, _ = ref.form_electrolytes(ref.JL, liq, g)
                o, g, _, _ = ref.form_electrolytes(ref.JT, [x + y for x, y in zip(o_s, o_l)], g)
                A.append({'variable': 'FormElec.form_jp', 'time': 0.0, 'expected': 3.0, 'tolerance': fe.PIN,
                          'coords': {'lev': k, 'bin': b}})
                for s in range(1, NSALT + 1):
                    A.append({'variable': 'Aerosol.elec_s_reformed', 'time': 0.0, 'expected': E_s[s],
                              'tolerance': {'rel': 1e-5, 'abs': 1e-12 * scale},
                              'coords': {'lev': k, 'bin': b, 'salt': s}})
            else:
                jp = ref.JS if st[(k, b)] == 1 else ref.JT
                o, g, _, _ = ref.form_electrolytes(jp, tot, g)
            for c, i in ((2, 1), (3, 2), (5, 3)):
                A.append({'variable': 'Aerosol.r_formed', 'time': 0.0, 'expected': o[i] / conv1a[k - 1],
                          'tolerance': {'rel': REL, 'abs': 1e-12 * scale / conv1a[k - 1]},
                          'coords': {'lev': k, 'bin': b, 'comp': c}})
        for gi in (2, 3, 4):
            A.append({'variable': 'Aerosol.gas_formed', 'time': 0.0, 'expected': g[gi - 1],
                      'tolerance': {'rel': 1e-5, 'abs': 1e-12}, 'coords': {'lev': k, 'gas': gi}})
    desc = (
        f"The state of {fe.FE_TEST} with every section of levels 1 and 2 that is not all solid put on the mixed route "
        f"(Aerosol.phase_mix_sub = 1: ASTEM_flux_mix, jphase = jtotal) and its solid phase Aerosol.r_solid set to "
        f"{SOLID_FRAC} of each of its components (WRF never put a section on this route over steps 364-413 of the "
        "chem_opt = 170 run, so the state is chosen). MOSAIC's form_electrolytes after the sub-step (ASTEM_semi_volatiles, "
        "module_mosaic_therm.F 5990-6016): on a mixed-route section form_electrolytes(jsolid) on the solid phase (mount "
        "FormElecS; it degasses the nitrate and chloride no solid salt takes, here every one of them in the sulfate-rich "
        "sections), form_electrolytes(jliquid) on the liquid phase (FormElecL; it keeps them as dissolved acids), the "
        "phases summed, form_electrolytes(jtotal) on the sum (FormElec); elsewhere one call by the section's phase; the "
        "sections walked in order with one gas store. Expected from tools/mosaic_form_electrolytes_ref.py (a "
        "transcription of form_electrolytes that reproduces WRF's PH records to round-off), the walk starting from no "
        "gas (gas_formed is the change, and no chloride deficit occurs here). Asserted: FormElec.form_jp (jtotal, exactly) "
        "and the solid salts FormElecS re-formed (Aerosol.elec_s_reformed, the phase update's MESA start) on the "
        "mixed-route sections; r_formed's nitrate, chloride and ammonium on every section of levels 1-2 (rel 1e-9; it "
        "does not depend on conv1a); gas_formed of HNO3, HCl and NH3 (nmol/m3) and the salts at rel 1e-5 (conv1a here "
        "is the dump's cairclm, the document's is formed from the meteorology).")
    t = {'id': TEST, 'description': desc, 'time_span': t0['time_span'],
         'parameter_overrides': t0['parameter_overrides'], 'initial_conditions': ic, 'assertions': A}
    a['tests'] = [x for x in a['tests'] if x['id'] != TEST] + [t]
    fe.AEROSOL.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + '\n')
    print(f'{fe.AEROSOL.name}: {TEST}, {len(A)} assertions, {len(mixed)} mixed-route sections')


if __name__ == '__main__':
    main()
