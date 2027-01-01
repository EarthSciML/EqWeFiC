#!/usr/bin/env python3
"""The tolerance mode's gas chemistry integrated level by level (tolerance-mode run-config edit, idempotent).

usage: set_gaschem_groups.py <in tolerance run.json> <out run.json>

The gaschem leaf (CBM-Z with KPP's Rodas3) chooses its step sizes from its own error estimate. Alone in the schedule it
takes one sequence of steps for the whole domain, so a cell's step sizes, and its result, depend on what the other cells
hold and on how many there are. This puts the leaf in a subcycle grouped by level, as set_gaschem_kpp.py does for the
WRF-Chem-rule mode: each level takes its own steps from its own error, and carries its own step size from one chemistry
step to the next.

The method and its tolerances stay as they are: KPP_Rodas3, the integrator's PI controller, relative tolerance 1e-3,
absolute tolerance 1 molecule cm-3, first step 0.6 s. The subcycle's limit is the 60 s chemistry step, so the leaf runs
once a step on each level. The linear solver becomes static_block_lu: a level's matrix is factored over its sparsity
pattern in one fixed order without a pivot search (EarthSciIntegrator #527), as KPP's own sparse LU does.
"""
import json
import sys

src, dst = sys.argv[1], sys.argv[2]
d = json.load(open(src))


def edit(seq):
    for i, n in enumerate(seq):
        if n.get("id") == "gaschem_levels":
            return True
        if n.get("leaf") == "gaschem":
            leaf = dict(n, linsolve="static_block_lu")
            seq[i] = {"id": "gaschem_levels", "subcycle": leaf, "limits": [{"max": 60}], "group": ["lev"]}
            return True
        if "sequence" in n and edit(n["sequence"]):
            return True
    return False


assert edit(d["schedule"]["sequence"]), "no gaschem leaf"
if "set_gaschem_groups.py" not in d.get("description", ""):
    d["description"] = d.get("description", "") + (
        " set_gaschem_groups.py: the gaschem leaf per level, each level with its own step sizes.")
json.dump(d, open(dst, "w"), indent=1)
