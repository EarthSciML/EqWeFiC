#!/usr/bin/env python3
"""The tolerance mode's emissions and vertical mixing as one leaf under error control.

usage: set_tolerance_mixing.py <in run.json> <out run.json>

mk_mix.py's schedule adds the emissions of the whole chemistry step first and then mixes gases and particles in one
theta step each, as WRF-Chem does. Over a long step that drives some gases negative in the lowest levels (ammonia, on
columns of a 3D run with a 600 s step), which WRF-Chem hides with a floor; and the splitting and the mixing's own error
do not shrink with the mode's tolerance. Here the three operators (emissions, gas_mix, particle_mix) advance together
with Rodas3, which chooses its steps from its error estimate:
  - control.reltol is the ASTEM sub-steps' (astem_substeps.tolerance.reltol), so run this last, after
    set_tolerance_locate.py;
  - control.abstol is the sub-steps' for Aerosol.r and Aerosol.n, Aerosol.r's for the hysteresis water Aerosol.hysw (a
    mixing ratio of the same kind), and 1 molecule cm-3 for every gas of CBMZColumn. The
    gases are listed from the model: a state without an entry would have the default, 1e-6;
  - the banded linear solver, the symbolic Jacobian and the frozen deposition velocity Aerosol.vd_mixed are the particle
    mixing's (set_tolerance_mode.py says why the velocity is frozen). A frozen value is taken at the start of each step
    of the leaf. The theta leaf takes one step, so it held the velocity over the whole chemistry step; here the velocity
    follows the state from one step of the leaf to the next, and the error estimate does not see the error of holding
    it over a step.
The input config, with its separate leaves, stays the source of the chem-column example's plan for steps 1 and 2, in
which nothing mixes (first_steps.py).
The WRF-Chem-rule mode keeps WRF-Chem's order, step and floor. No model document changes.
"""
import json
import sys
from pathlib import Path

OPERATORS = ["emissions", "gas_mix", "particle_mix"]
GAS_ABSTOL = 1.0  # molecules cm-3


def gases(model):
    """CBMZColumn's states: the left-hand sides D(x)/Dt of the document that defines it."""
    ref = json.load(open(model))["models"]["CBMZColumn"]["ref"]
    comp = json.load(open(model.parent / ref))["models"]["CBMZColumn"]
    lhs = [e["lhs"] for e in comp["equations"]]
    return sorted(x["args"][0] for x in lhs if isinstance(x, dict) and x["op"] == "D")


src, dst = Path(sys.argv[1]), sys.argv[2]
d = json.load(open(src))
seq = d["schedule"]["sequence"]
if [n.get("leaf") for n in seq[:3]] != OPERATORS:
    raise SystemExit(f"{src}: the schedule does not start with the leaves {OPERATORS}")
tol = next(n for n in seq if n.get("id") == "astem_substeps")["tolerance"]
abstol = {k: tol["abstol"][k] for k in ("Aerosol.r", "Aerosol.n")}
abstol["Aerosol.hysw"] = abstol["Aerosol.r"]
abstol.update({f"CBMZColumn.{g}": GAS_ABSTOL for g in gases(src.resolve().parent / d["model"])})
mix = seq[2]
seq[:3] = [{"id": "emissions_mixing", "leaf": OPERATORS, "alg": "Rodas3",
            "control": {"reltol": tol["reltol"], "abstol": abstol},
            "linsolve": mix["linsolve"], "jacobian": mix["jacobian"], "freeze": mix["freeze"]}]
d["description"] = d.get("description", "") + (
    " set_tolerance_mixing.py: emissions, gas mixing and particle mixing as one Rodas3 leaf under error control.")
json.dump(d, open(dst, "w"), indent=1, ensure_ascii=False)
print("ok", dst, len(seq[0]["control"]["abstol"]), "absolute tolerances")
