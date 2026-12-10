"""The WRF-Chem-rule model of a multi-step case: WRF-Chem's fixed Kelvin procedure in place of the Kelvin solve.

usage: python3 make_kelvin_pass_model.py <case dir>

Reads <case>/couplings/eqatmchem_scm_aerosol.esm (the case's model, with the Kelvin unknown mounted by
make_aerosol_case.py and add_kelvin_pass_water_diag.py applied) and writes beside it
eqatmchem_scm_aerosol_kelpass.esm, the same model with
  - the Kelvin solve's mount (model Kelvin) and its three coupling edges (Kelvin.aw -> GasParticle.ah2o_a,
    Ps.aw0 -> Kelvin.aw0, Ps.kelvin_residual -> Kelvin.residual) removed, and
  - GasParticle.ah2o_a fed from the state Aerosol.aw_kel, which the run config's maps write
    (Ps.aw_start, then Ps.aw_pass ten times: add_kelvin_pass_nodes.py --mode wrf).
A map cannot write the solve's unknown Kelvin.aw (EarthSciIntegrator refuses a solved algebraic unknown as a
map target, spec/plan.md section 5.1.5, name_wrong_kind) nor the array parameter GasParticle.ah2o_a
(unsupported_map_parameter_target, D146 allows scalar parameters only), and an algebraic unknown that an
equation reads must be solved (algebraic_unknown_unsolved), so the WRF-Chem-rule runs need a model without
the Kelvin unknown; the tolerance runs keep eqatmchem_scm_aerosol.esm and its Kelvin solve.

Idempotent: the output is regenerated from the case's model each time. Run it AFTER every other edit of
couplings/eqatmchem_scm_aerosol.esm (and after msrun.make_case sets the case's defaults), and again whenever
that file changes.
"""
import json
import sys
from pathlib import Path

case = Path(sys.argv[1])
src = case / "couplings/eqatmchem_scm_aerosol.esm"
dst = case / "couplings/eqatmchem_scm_aerosol_kelpass.esm"
s = src.read_text()
ind = 1 if s.startswith("{\n \"") else 2
doc = json.loads(s)
if "Kelvin" not in doc["models"]:
    sys.exit(f"{src}: no Kelvin mount (expected the case's model with the Kelvin unknown)")
if "aw_kel" not in doc["models"]["Aerosol"]["variables"]:
    sys.exit(f"{src}: no Aerosol.aw_kel (apply add_kelvin_pass_water_diag.py first)")
del doc["models"]["Kelvin"]


def touches_kelvin(c):
    return any(isinstance(c.get(k), str) and c[k].startswith("Kelvin.") for k in ("from", "to"))


cs = [c for c in doc["coupling"] if not touches_kelvin(c)]
assert len(doc["coupling"]) - len(cs) == 3, len(doc["coupling"]) - len(cs)
cs.append({"type": "variable_map", "from": "Aerosol.aw_kel", "to": "GasParticle.ah2o_a", "transform": "param_to_var",
           "description": "the bin water activity WRF-Chem's fixed Kelvin procedure leaves, written by the run "
                          "config's maps (Ps.aw_start, then Ps.aw_pass), in place of the Kelvin solve's unknown"})
doc["coupling"] = cs
md = doc["metadata"]
md["name"] = md["name"].removesuffix("KelvinPass") + "KelvinPass"
note = ("\n\nWRF-CHEM-RULE VARIANT (make_kelvin_pass_model.py): no Kelvin solve; GasParticle.ah2o_a is the state "
        "Aerosol.aw_kel, which the run config sets by WRF-Chem's fixed Kelvin procedure (maps from Ps.aw_start "
        "and Ps.aw_pass).")
if note not in md.get("description", ""):
    md["description"] = md.get("description", "") + note
dst.write_text(json.dumps(doc, indent=ind, ensure_ascii=False) + ("\n" if s.endswith("\n") else ""))
print("ok", dst)
