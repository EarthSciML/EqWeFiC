"""The column case as one run over all columns of a grid: every component lifted over west_east and south_north.

  lift_case.py <case> <run config> <columns west_east> <columns south_north>

Writes <run config's name>_grid.run.json, its model and the aerosol's own document beside the run config. The lift is
recorded (EarthSciIntegrator's run config key `lifts`), so the plan is one column's with the grid beside it.
Lifting a reaction system (the gas mechanism) needs an EarthSciAST later than 0.23.0.
"""
import json
from pathlib import Path
import sys

config, extents = Path(sys.argv[1]) / "couplings" / sys.argv[2], [int(n) for n in sys.argv[3:5]]
run = json.loads(config.read_text())
model = json.loads((config.parent / run["model"]).read_text())
# lift_over belongs to a mount, so the two components the document writes out itself are mounted too
own = {k: model[k] for k in ("esm", "metaparameters", "index_sets")}
own.update(metadata={"name": "Aerosol"}, models={"Aerosol": model["models"]["Aerosol"]})
(config.parent / "aerosol_own.esm").write_text(json.dumps(own))
model["models"]["Aerosol"] = {"ref": "./aerosol_own.esm", "model": "Aerosol",
                              "bindings": {k: k for k in model["metaparameters"]}}
axes = ("west_east", "south_north")
model["index_sets"].update({a: {"kind": "interval", "size": n} for a, n in zip(axes, extents)})
for kind in ("models", "reaction_systems"):
    for mount in model[kind].values():
        mount["lift_over"] = list(axes)
name = config.name.replace(".run.json", "_grid")
(config.parent / f"{name}.esm").write_text(json.dumps(model))
run.update(model=f"{name}.esm", esm_integrator="0.2.0", lifts="recorded")
(config.parent / f"{name}.run.json").write_text(json.dumps(run, indent=1) + "\n")
print(config.parent / f"{name}.run.json")
