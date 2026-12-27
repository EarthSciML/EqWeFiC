#!/usr/bin/env python3
"""The sections' numbers fitted to their dry volume, where WRF-Chem does it (run-config edit, both modes, idempotent).

usage: add_number_fit.py <run.json>...

The map number_fit (Aerosol.n <- Aerosol.n_fitted) keeps each section's mean dry particle volume within the section. It
runs twice in a step, as in WRF-Chem: at the aerosol solver's entry, right after conform_electrolytes
(mosaic_dynamic_solver, conform_aerosol_number), and at the end of coagulation (mosaic_coag_1clm, after its max(0, n)).

Both modes need it. A section's mass and number are one particle size only while that size lies in the section; section
moving and coagulation read it to place the mass. The map does nothing to a number within the limits, whatever the step.
"""
import json
import sys

for path in sys.argv[1:]:
    d = json.load(open(path))
    d["operators"]["number_fit"] = {"map": {"Aerosol.n": "Aerosol.n_fitted"}}
    steps = [n for n in d["schedule"]["sequence"] if n.get("map") != "number_fit"]
    entry = next(i for i, n in enumerate(steps) if n.get("id") == "conform_entry")
    steps.insert(entry + 1, {"id": "number_fit_entry", "map": "number_fit"})
    coagulation = next(i for i, n in enumerate(steps) if "coagulation" in (n.get("leaf"), *n.get("frozen", [])))
    steps.insert(coagulation + 1, {"id": "number_fit_coagulation", "map": "number_fit"})
    d["schedule"]["sequence"] = steps
    if "add_number_fit.py" not in d.get("description", ""):
        d["description"] = d.get("description", "") + (
            " add_number_fit.py: the number fitted to the section after conform_entry and after coagulation.")
    json.dump(d, open(path, "w"), indent=1)
    print("wrote", path)
