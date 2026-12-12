#!/usr/bin/env python3
"""Fill the inline tests of components/land_surface/noah/snow_evaporation.esm from the
cold-season Noah replays (data/eqwefic/noah_stage2/cold_in_* and cold_r64t_*, the real64
kernels/noah_driver at ESM_DT = 1e-6 s).

Inputs that SNOPAC never sees directly are reconstructed from independent publishers:
PENMAN's ETP from its own epsca, rch (ETP = EPSCA RCH / LVS), and EVAPO's unweighted fluxes
from SFLX's weighted ones divided by (1 - sncovr) (etp > 0 steps only; EVAPO is not called
otherwise). The expected values are SNOPAC's and SFLX's own outputs.
Usage: fill_snow_evaporation_tests.py <snow_evaporation.esm>
"""
import json, sys
D = '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/noah_stage2'
LV, LS = 2.501e6, 2.83e6
STEPS = [('A', 1761, 'melting pack, etp > 0, sncovr 0.21'),
         ('D', 553, 'the thinnest melting pack of the set (sneqv 1.3e-6 m), etp > 0'),
         ('C', 2141, 'frost onto the pack, etp < 0 over a stable sunlit surface (ribb 7.2, fdown 249): the adjustment applies'),
         ('B', 658, 'frost onto a full pack (sncovr 0.98), etp < 0 with ribb 0.74: the adjustment applies'),
         ('A', 101, 'frost onto a thin pack, etp < 0 with ribb 0.062 < 0.1: no adjustment')]


def load(c, s):
    vi = json.load(open(f'{D}/cold_in_{c}{s}.json'))['vars']
    vo = json.load(open(f'{D}/cold_r64t_{c}{s}.json'))['vars']
    g = lambda v, k: (v[k]['data'][0] if len(v[k]['data']) == 1 else v[k]['data'])
    return (lambda k: g(vi, k)), (lambda k: g(vo, k))


def vec(vals):
    return {"op": "faq", "output_idx": ["k"], "args": [], "ranges": {"k": {"from": "lev"}},
            "expr": {"op": "index", "args": [{"op": "const", "args": [], "value": vals}, "k"]}}


def a(var, e, rel=1e-9, ab=1e-15):
    return {"variable": var, "time": 0.0, "expected": e, "tolerance": {"rel": rel, "abs": ab}}


def main(path):
    doc = json.load(open(path))
    m = doc['models']['NoahSnowEvaporation']
    tests = []
    for c, s, what in STEPS:
        I, O = load(c, s)
        sn = O('sncovr'); lvs = (1 - sn) * LV + sn * LS
        etp = O('epsca') * O('rch') / lvs
        w = (1 - sn) if etp > 0 else None
        un = (lambda x: x / w) if w else (lambda x: 0.0 * x)
        po = {"snow": 1.0, "etp": etp, "ribb": I('ribb'), "fdown": O('fdown'), "sncovr": sn,
              "edir": un(O('edir')), "ec": un(O('ec')), "ett": un(O('ett')),
              "ex": O('sno_ex_raw'), "eta_kinematic_nopac": 0.0}
        et = [un(x) for x in O('et')]
        esr = O('sno_esnow2') / O('dt')
        A = [a("etp_snopac", O('etp') / lvs), a("esnow", O('esnow') / LS), a("esnow_rate", esr),
             a("dew", O('dew')), a("etanrg", O('sno_etanrg'), ab=1e-12),
             a("eta_kinematic", O('eta_kinematic')),
             a("edir_sflx", O('edir'), ab=1e-12), a("ec_sflx", O('ec'), ab=1e-12),
             {"variable": "et_sflx", "time": 0.0, "reduce": "Linf_error", "expected": 0.0,
              "reference": vec(O('et')), "tolerance": {"abs": 1e-12, "rel": 0.0}},
             a("melt", O('sno_ex_raw')), a("desd_dt", -(esr + O('sno_ex_raw'))),
             a("dew_to_soil", 0.0, rel=0.0, ab=0.0)]
        tests.append({"id": f"cold_case{c}_step{s}",
                      "description": f"Reference: WRF 4.8 em_scm_xy COLD-SEASON single-column run, data/eqwefic/noahcold_scm, dumped by ctessum-claude/WRF branch earthsciml-instrumented-noahcold and replayed through the real64 (-fdefault-real-8) kernels/noah_driver at ESM_DT = 1e-6 s (data/eqwefic/noah_stage2/cold_r64t_{c}{s}.json). Step {s} of case {c}: {what}. The inputs SNOPAC does not receive as arguments are reconstructed from independent publishers -- ETP from PENMAN's own epsca and rch (ETP = EPSCA RCH/LVS), EVAPO's unweighted fluxes from SFLX's weighted ones over (1 - sncovr) -- so etp_snopac, esnow, etanrg and the moisture flux test SNOPAC's split, not the reconstruction. Expected: SFLX's reported etp (energy, over the blended latent heat), esnow (over LSUBS), dew and eta_kinematic, the published sno_etanrg, and esnow_rate = sno_esnow2/dt. ex is the pre-limiter melt rate sno_ex_raw. rel 1e-9 (real64 kernel); fill: tools/fill_snow_evaporation_tests.py.",
                      "parameter_overrides": po, "time_span": {"start": 0.0, "end": 1.0},
                      "_et": et, "assertions": A})
    # snow-free pass-through
    I, O = load('D', 1787)
    po = {"snow": 0.0, "etp": O('epsca') * O('rch') / LV, "ribb": I('ribb'), "fdown": O('fdown'), "sncovr": 0.0,
          "edir": O('edir'), "ec": O('ec'), "ett": O('ett'), "ex": 0.0, "eta_kinematic_nopac": O('eta_kinematic')}
    tests.append({"id": "cold_caseD_step1787_snow_free",
                  "description": "Snow-free pass-through, case D step 1787 of the same replay set (sno_branch 0, NOPAC): with snow = 0 every *_sflx output is the NOPAC value unchanged, the moisture flux is NOPAC's ETA_KINEMATIC, nothing melts, the dew goes to the soil and the pack budget is zero.",
                  "parameter_overrides": po, "time_span": {"start": 0.0, "end": 1.0}, "_et": O('et'),
                  "assertions": [a("edir_sflx", O('edir'), rel=0.0, ab=0.0), a("ec_sflx", O('ec'), rel=0.0, ab=0.0),
                                 {"variable": "et_sflx", "time": 0.0, "reduce": "Linf_error", "expected": 0.0,
                                  "reference": vec(O('et')), "tolerance": {"abs": 0.0, "rel": 0.0}},
                                 a("eta_kinematic", O('eta_kinematic'), rel=0.0, ab=0.0),
                                 a("melt", 0.0, rel=0.0, ab=0.0), a("dew_to_soil", 1.0, rel=0.0, ab=0.0),
                                 a("desd_dt", 0.0, rel=0.0, ab=0.0)]})
    for t in tests:
        et = t.pop('_et')
        t['parameter_overrides']['et'] = et
    m['tests'] = tests
    open(path, 'w').write(json.dumps(doc, indent=1) + '\n')


if __name__ == '__main__':
    main(sys.argv[1])
