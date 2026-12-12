#!/usr/bin/env python3
"""Bring EqWeFiC's finite-step section moving (branch section-moving-remap) into a case, and make the WRF-rule run
config use it (idempotent).

usage: apply_secmove_finite.py <case> <eqwefic worktree> <in run.json> <out run.json>

Model files (EqWeFiC PR, copied or applied as that PR applies them, since the case's coupling documents carry
case-only edits):
  components/aerosol/mosaic/section_moving.esm, mosaic_movesect_parameters.esm   copied from the worktree
  couplings/chem170_column.esm      Join.dmass_dry (the dry mass one nmol/m3 of each condensing gas adds)
  couplings/eqatmchem_scm_aerosol.esm  Aerosol.dmass_dry <- Join.dmass_dry, Aerosol.dmdt_grown, SecMoveStep.dmdt <-
                                    Aerosol.dmdt_grown
Run config (case-only): the section-moving leaf becomes ONE ForwardEuler step with SecMoveStep.dt_step bound to the
node (bind_dt on the secmove operator, beside Aerosol.dt_grown), which is WRF-Chem's move_sections over the ASTEM
call's whole growth; it was a BackwardEuler step of the infinitesimal rate evaluated at the post-growth state.
"""
import json
import shutil
import sys
from pathlib import Path

case, wt, rin, rout = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
for f in ("section_moving.esm", "mosaic_movesect_parameters.esm"):
    shutil.copy(wt / "components/aerosol/mosaic" / f, case / "components/aerosol/mosaic" / f)

C = case / "couplings"
wtj = json.load(open(wt / "couplings/chem170_column.esm"))
wJ = wtj["models"]["Join"]
p = C / "chem170_column.esm"
d = json.load(open(p))
J = d["models"]["Join"]
J["variables"]["dmass_dry"] = wJ["variables"]["dmass_dry"]
J["equations"] = [e for e in J["equations"] if e.get("lhs") != "dmass_dry"] + \
    [e for e in wJ["equations"] if e.get("lhs") == "dmass_dry"]
json.dump(d, open(p, "w"), indent=1)

wta = json.load(open(wt / "couplings/eqatmchem_scm_aerosol.esm"))
wA = wta["models"]["Aerosol"]
p = C / "eqatmchem_scm_aerosol.esm"
d = json.load(open(p))
A = d["models"]["Aerosol"]
for v in ("dmass_dry", "dmdt_grown"):
    A["variables"][v] = wA["variables"][v]
A["variables"]["dr_secmove"]["description"] = wA["variables"]["dr_secmove"]["description"]
A["equations"] = [e for e in A["equations"] if e.get("lhs") != "dmdt_grown"] + \
    [e for e in wA["equations"] if e.get("lhs") == "dmdt_grown"]
want = [c for c in wta["coupling"] if c.get("type") == "variable_map" and
        (c.get("from"), c.get("to")) in (("Join.dmass_dry", "Aerosol.dmass_dry"), ("Aerosol.dmdt_grown", "SecMoveStep.dmdt"))]
assert len(want) == 2
have = {(c.get("from"), c.get("to")) for c in d["coupling"]}
d["coupling"] += [c for c in want if (c["from"], c["to"]) not in have]
json.dump(d, open(p, "w"), indent=1)

r = json.load(open(C / rin))
r["operators"]["secmove"]["bind_dt"] = {"Aerosol.dt_grown": "node", "SecMoveStep.dt_step": "node"}
sm = next(n for n in r["schedule"]["sequence"] if n.get("id") == "section_moving")
for k in ("linsolve", "jacobian"):
    sm.pop(k, None)
sm["alg"] = "ForwardEuler"
tag = (" ROUND 8 (2026-12-09): section moving is WRF-Chem's move_sections over the ASTEM call's whole growth (EqWeFiC "
       "section-moving-remap: SecMoveStep.dt_step bound to the node, one ForwardEuler step), not a BackwardEuler step "
       "of the infinitesimal rate at the post-growth state.")
if tag not in r.get("description", ""):
    r["description"] = r.get("description", "") + tag
json.dump(r, open(C / rout, "w"), indent=1, ensure_ascii=False)
print("ok", case)
