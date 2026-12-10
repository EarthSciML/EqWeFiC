#!/usr/bin/env python3
"""WRF-Chem-rule case and run config: the stored water after a sub-step's MESA update is the water MESA last
evaluated, which is one salt update behind when MESA stops at its iteration cap (case-only; idempotent).

  add_mesa_lag_water.py <case dir> <in run config> <out run config> [--maxiter 80]

WRF-Chem's mesa_ptc (module_mosaic_therm.F) runs, for itdum = 1 .. nmax_mesa (80): mesa_flux_salt (which forms the
liquid electrolytes and, through compute_activities, water_a from the current salts), the convergence test, then
the salt update. When it converges it returns before updating, so water_a belongs to the returned salts. When it
reaches nmax_mesa it returns after the 80th update with water_a from the 80th evaluation, i.e. from the salts
before that update. ASTEM's post-sub-step phase update (ASTEM_update_phase_eqblm -> MESA_PTC) leaves that water_a,
and it is what the step stores in rsub. EarthSciIntegrator's `relax` (D173) takes the same passes, so the salts
match, but the case's stored water (water_phase: Aerosol.water_out <- water_out_update) was formed from the
returned salts. At level 50, sections 2-4 (the only mixed sections of the column: aH2O 0.47, sulfate-rich), MESA
reaches the cap at every step (the ASTEM tape of step 364: calls 158-160 exit at pass 81 with outcome 3), and the
stored water was 0.4% below WRF-Chem's: -0.009 of the reset runs' aerosol-water bias.

This reproduces WRF-Chem's water without touching the iteration: the update's salts are saved, MESA is run for
maxiter - 1 passes (the same passes, so it stops at the same salts whenever WRF-Chem's stops earlier, and
otherwise at the salts of the last evaluation), the stored water is formed there (water_phase), the salts are
restored and MESA is run again with the full maxiter from the same start (identical passes, the salts WRF-Chem
returns), and the stored water is zeroed where the section ends all solid (water_solid: water_out_phase).

Case edit (eqatmchem_scm_aerosol.esm): Aerosol.e_salt_hold, a zero-tendency copy of Mesa.elec_s (the solid
electrolytes; a map's source must be an observed, and the first fifteen are Mesa.e_salt), and its observed
Aerosol.e_salt_held (those fifteen).
Run config: maps salt_hold (Aerosol.e_salt_hold <- Mesa.elec_s), salt_restore (Mesa.e_salt <- Aerosol.e_salt_held),
water_solid (Aerosol.water_out <- Aerosol.water_out_phase); in the ASTEM sub-step after phase_update:
salt_hold, mesa_phase_last (mesa_phase with maxiter - 1), water_phase, salt_restore, mesa_phase, water_solid.
"""
import copy
import json
import sys
from pathlib import Path

args = sys.argv[1:]
maxiter = 80
if "--maxiter" in args:
    i = args.index("--maxiter"); maxiter = int(args[i + 1]); del args[i:i + 2]
case, rc_in, rc_out = Path(args[0]), args[1], args[2]

pa = case / "couplings/eqatmchem_scm_aerosol.esm"
d = json.load(open(pa))
a = d["models"]["Aerosol"]
V = a["variables"]
assert "water_out_phase" in V and "water_out_update" in V, "needs add_water_phase_diag.py and add_water_update_diag.py"
if "e_salt_hold" not in V:
    # a map's source must be an observed: hold Mesa.elec_s (the solid electrolytes, e_salt for the fifteen salts)
    V["e_salt_hold"] = {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "el"], "default": 0.0,
                        "description": "CASE ONLY (WRF-Chem rule): a zero-tendency copy of Mesa.elec_s (its first "
                                       "fifteen entries are Mesa.e_salt), the salts the post-sub-step MESA update "
                                       "starts from (map salt_hold), restored by the map salt_restore after the "
                                       "stored water is formed one pass short of MESA's cap."}
    a["equations"].append({"lhs": {"op": "D", "args": ["e_salt_hold"], "wrt": "t"}, "rhs": 0.0})
    V["e_salt_held"] = {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "salt"],
                        "description": "CASE ONLY: the fifteen soluble salts of e_salt_hold, the map salt_restore's "
                                       "source."}
    a["equations"].append({"lhs": "e_salt_held", "rhs": {
        "op": "faq", "output_idx": ["k", "b", "s"], "args": [],
        "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}, "s": {"from": "salt"}},
        "expr": {"op": "index", "args": ["e_salt_hold", "k", "b", "s"]}}})
    pa.write_text(json.dumps(d, indent=1) + "\n")

rc = json.load(open(case / "couplings" / rc_in))
ops = rc["operators"]
ops["salt_hold"] = {"map": {"Aerosol.e_salt_hold": "Mesa.elec_s"}}
ops["salt_restore"] = {"map": {"Mesa.e_salt": "Aerosol.e_salt_held"}}
ops["water_solid"] = {"map": {"Aerosol.water_out": "Aerosol.water_out_phase"}}
assert ops["water_phase"] == {"map": {"Aerosol.water_out": "Aerosol.water_out_update"}}, ops["water_phase"]


def edit(seq):
    ids = [n.get("id") for n in seq]
    if "mesa_phase" in ids and "water_phase" in ids:
        if "mesa_phase_last" in ids:
            return True
        i = ids.index("mesa_phase")
        assert ids[i + 1] == "water_phase", ids
        mp = seq[i]
        assert mp["method"].get("maxiter") == maxiter, mp["method"].get("maxiter")
        assert mp["method"]["relax"] and mp["method"].get("on_maxiter") == "accept"
        last = copy.deepcopy(mp)
        last["id"] = "mesa_phase_last"
        last["method"]["maxiter"] = maxiter - 1
        seq[i:i + 2] = [{"id": "salt_hold", "map": "salt_hold"}, last, {"id": "water_phase", "map": "water_phase"},
                        {"id": "salt_restore", "map": "salt_restore"}, mp,
                        {"id": "water_solid", "map": "water_solid"}]
        return True
    for n in seq:
        for sub in ([n["sequence"]] if "sequence" in n else []) + ([n["subcycle"]["sequence"]] if "subcycle" in n else []):
            if edit(sub):
                return True
    return False


assert edit(rc["schedule"]["sequence"]), "no mesa_phase/water_phase pair"
tag = "add_mesa_lag_water.py"
if tag not in rc.get("description", ""):
    rc["description"] = rc.get("description", "") + (
        f" 2026-12-10 (run_configs/{tag}): the stored water after the post-sub-step MESA update is formed at the "
        f"salts of MESA's last evaluation, as mesa_ptc leaves water_a when it reaches nmax_mesa = {maxiter} (one "
        f"update behind): mesa_phase_last ({maxiter - 1} passes) then water_phase, the salts restored (salt_hold, "
        f"salt_restore) and mesa_phase run with {maxiter}, then water_solid.")
json.dump(rc, open(case / "couplings" / rc_out, "w"), indent=1)
open(case / "couplings" / rc_out, "a").write("\n")
print("wrote", case / "couplings" / rc_out)
