#!/usr/bin/env python3
"""Fill the inline tests of the sections' numbers in couplings/eqatmchem_scm_aerosol.esm from WRF-Chem's records.

  python3 tools/fill_aerosol_number_tests.py number_fit|coagulation <column> <mosaic dump> <request> <level>...

<mosaic dump> is what WRF-Chem's recorder writes of one column's aerosol step (esm_dump_mosaic_<call>.json) and <request>
a file with the same column's line of examples/conus-chem/column_requests.py; <level> counts from 1.
  number_fit   the state MOSAIC gets; Aerosol.n_fitted against the numbers that enter move_sections, which
               conform_aerosol_number has fitted and the gas-particle transfer leaves alone
  coagulation  the state coagulation gets; CoagEntry.dp_dry and AerChem.dn_coag against the
               dry diameters coagsolv is given and the rates it forms
The document's test column has more levels than the records; the levels above the record's repeat its highest one. The
document's base state is its own column's and stays: the perturbation geopotential is chosen so that each layer has the
record's inverse density, from which and the record's potential temperature follow its pressure and temperature.
"""
import json
from pathlib import Path
import sys

import numpy as np

DOC = Path(__file__).resolve().parents[1] / "couplings/eqatmchem_scm_aerosol.esm"
FIT = ("Aerosol.n_fitted", 1e-4, 0.0,
       "The number fitted to each section's dry volume. A column of a WRF-Chem run over the United States as MOSAIC gets "
       "it; expected are the numbers entering move_sections, after conform_aerosol_number.")
COAG = ("AerChem.dn_coag", 0.13, 1e-6,
        "Coagulation on the state's own dry mass, volume and density. A column of a WRF-Chem run over the United States as "
        "coagulation gets it, the first section empty at one level; expected are the dry diameters coagsolv is given and "
        "its rates over the molar density of air. The rates also depend on the aerosol water, which here is the "
        "document's own and not the one WRF-Chem stored: that is the rates' 13%. Given WRF-Chem's water they agree to "
        "5e-4 or better wherever they exceed 1e-5.")

what, column, dump, request, *levels = sys.argv[1:]
text = DOC.read_text()
doc = json.loads(text)
tests = doc["models"]["Aerosol"]["tests"]
base = next(t for t in tests if t["id"] == "eqatmchem_scm_aerosol_step364_water_zsr")
nlev = len(base["initial_conditions"]["Aerosol.n"])
d = json.load(open(dump))["vars"]


def rec(k):
    return np.asarray(d[k]["data"], float).reshape(d[k]["shape"], order="F")


have = rec("cairclm").size


def padded(x):
    x = np.asarray(x, float)
    if x.ndim == 0 or x.shape[0] not in (have, have + 1):
        return x.tolist()
    return np.concatenate([x, np.repeat(x[-1:], nlev - have, axis=0)]).tolist()


def base_state(name):
    d = json.loads((DOC.parent / "tests/chem170met_base_state_inputs.esm").read_text())
    return np.array(d["expression_templates"][name]["body"]["expr"]["args"][0]["value"])


values = json.loads(Path(request).read_text())["values"]
num, mass, hysw = (rec(k).astype(int) - 1 for k in ("numptr_aer", "massptr_aer", "hyswptr_aer"))
variable, tol, floor, note = FIT if what == "number_fit" else COAG
rsub = rec("rsub_in" if what == "number_fit" else "rsub_newnuc")
want = rec("ms_rsub_bef")[num] if what == "number_fit" else rec("rate_coag_num") / rec("cairclm")
states = set(base["initial_conditions"])
start = {**base["initial_conditions"], **{k: padded(v) for k, v in values.items() if k in states}}
start.update({"Aerosol.r": padded(np.moveaxis(rsub[mass], 2, 0).transpose(0, 2, 1)), "Aerosol.n": padded(rsub[num].T),
              "Aerosol.hysw": padded(rsub[hysw].T)})
geometry = ("phi_p", "mu_p", "mu_b", "p_top")
given = {k: padded(v) for k, v in values.items()
         if k in base["parameter_overrides"] and k.split(".")[1] not in geometry}
mu_p, mu_b = (base["parameter_overrides"]["EqAtmChemScm." + k] for k in ("mu_p", "mu_b"))
slope = (mu_b + mu_p) * np.array(given["EqAtmChemScm.alt_wrf"]) - mu_b * base_state("input_alpha_b")
given["EqAtmChemScm.phi_p"] = [0.0, *np.cumsum(-np.diff(base_state("input_eta_w")) * slope).tolist()]
new = {"id": f"eqatmchem_scm_aerosol_{column}_{what}", "description": f"{note} (tools/fill_aerosol_number_tests.py)",
       "time_span": base["time_span"], "parameter_overrides": {**base["parameter_overrides"], **given},
       "initial_conditions": start,
       "assertions": [{"variable": variable, "time": 0.0, "expected": float(want[b, k - 1]),
                       "tolerance": {"rel": tol, "abs": floor}, "coords": {"lev": k, "bin": b + 1}}
                      for k in map(int, levels) for b in range(want.shape[0])]}
if what == "coagulation":
    dry = rec("coag_dpdry")
    new["assertions"] += [{"variable": "CoagEntry.dp_dry", "time": 0.0, "expected": float(dry[b, k - 1]),
                           "tolerance": {"rel": 1e-4, "abs": 0.0}, "coords": {"lev": k, "bin": b + 1}}
                          for k in map(int, levels) for b in range(dry.shape[0])]
doc["models"]["Aerosol"]["tests"] = [t for t in tests if t["id"] != new["id"]] + [new]
DOC.write_text(json.dumps(doc, indent=2, ensure_ascii="\\u" in text) + "\n")
print(new["id"], len(new["assertions"]), "assertions")
