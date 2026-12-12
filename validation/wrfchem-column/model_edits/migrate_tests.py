"""Move the existing WRF-tape assertions on H2SO4 and MSA condensation from the rate assembly to
the non-volatile stage (EqWeFiC branch astem-non-volatiles). Repository only (cases carry no tests).

usage: python3 migrate_tests.py <eqwefic dir>

The values asserted do not change: at dt_nv = 0 NonVol.daer is gas kg, what Rates.daer was.
  Rates.daer[.., gas 1|5], Rates.dgas[.., 1|5]            -> NonVol.daer, NonVol.dgas
     (chem170_column.esm, eqatmchem_scm.esm, mosaic_column.esm)
  AstemRates.daer[.., 1|5], AstemRates.dgas[.., 1|5]      -> NonVol.daer, NonVol.dgas (mosaic_astem_rates.esm)
  Aerosol.dr_astem[.., comp 1]                             -> Aerosol.dr_nonvol (eqatmchem_scm_aerosol.esm)
Idempotent.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # jedit.py
import jedit as J  # noqa: E402

D = Path(sys.argv[1]) / "couplings"
RULES = {
    "chem170_column.esm": {("Rates.daer", "gas"): "NonVol.daer", ("Rates.dgas", "gas"): "NonVol.dgas"},
    "eqatmchem_scm.esm": {("Rates.daer", "gas"): "NonVol.daer", ("Rates.dgas", "gas"): "NonVol.dgas"},
    "mosaic_column.esm": {("Rates.daer", "gas"): "NonVol.daer", ("Rates.dgas", "gas"): "NonVol.dgas"},
    "mosaic_astem_rates.esm": {("AstemRates.daer", "gas"): "NonVol.daer", ("AstemRates.dgas", "gas"): "NonVol.dgas"},
    "eqatmchem_scm_aerosol.esm": {("Aerosol.dr_astem", "comp"): "Aerosol.dr_nonvol"},
}
WHICH = {"gas": (1, 5), "comp": (1,)}

for name, rules in RULES.items():
    p = D / name
    t = p.read_text()
    reps = []
    ms, me = J.span(t, ["models"])
    for mname, _, mvs, mve in J._dict_entries(t, ms):
        if t[mvs] != "{":
            continue
        tests = None
        for k, ks, vs, ve in J._dict_entries(t, mvs):
            if k == "tests":
                tests = vs
        if tests is None:
            continue
        for tvs, tve in J._list_entries(t, tests):
            asr = None
            for k, ks, vs, ve in J._dict_entries(t, tvs):
                if k == "assertions":
                    asr = vs
            if asr is None:
                continue
            for avs, ave in J._list_entries(t, asr):
                a = json.loads(t[avs:ave])
                for (var, axis), to in rules.items():
                    if a.get("variable") == var and a.get("coords", {}).get(axis) in WHICH[axis]:
                        for k, ks, vs, ve in J._dict_entries(t, avs):
                            if k == "variable":
                                reps.append((vs, ve, json.dumps(to)))
    for vs, ve, s in sorted(reps, reverse=True):
        t = t[:vs] + s + t[ve:]
    json.loads(t)
    if reps:
        p.write_text(t)
    print(name, len(reps), "assertions moved")
