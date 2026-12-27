#!/usr/bin/env python3
"""WRF-Chem-rule run config: the stored water after a sub-step's MESA update is the water MESA last evaluated, which is
one salt update behind when MESA stops at its iteration cap (run config only; idempotent).

  add_mesa_lag_water.py <case dir> <in run config> <out run config>

WRF-Chem's mesa_ptc (module_mosaic_therm.F) runs, for itdum = 1 .. nmax_mesa (80): mesa_flux_salt (which forms the
liquid electrolytes and, through compute_activities, water_a from the current salts, before it dissolves small
salts), the convergence test, then the salt update. When it converges it returns before updating, so water_a belongs
to the returned salts. When it reaches nmax_mesa it returns after the 80th update with water_a from the 80th
evaluation, i.e. from the salts before that update. ASTEM's post-sub-step phase update (ASTEM_update_phase_eqblm ->
MESA_PTC) leaves that water_a, and it is what the step stores in rsub. At level 50, sections 2-4 (the only mixed
sections of the column: aH2O 0.47, sulfate-rich), MESA reaches the cap at every step (the ASTEM tape of step 364:
calls 158-160 exit at pass 81 with outcome 3), and the stored water formed from the returned salts was 0.4% below
WRF-Chem's: -0.009 of the reset runs' aerosol-water bias.

EarthSciIntegrator's relax method (D173) takes the same passes, and its `last_pass` option (EarthSciIntegrator
PR #222, decision D221) sets a state after the solve to an observed evaluated at the iterate each section's last pass
started from, before that pass's snaps: water_a's salts. The post-sub-step MESA node mesa_phase gets
"last_pass": {"Aerosol.water_out": "Aerosol.water_out_update"} in place of the map water_phase that followed it, and
the map water_solid (Aerosol.water_out <- Aerosol.water_out_phase) then zeroes the stored water where the section
ends all solid at the returned salts. One MESA solve, as WRF-Chem takes.

water_solid runs once, right after the sub-steps (astem_substeps), not at the end of each: within them only it and
MESA's last pass read the stored water, and each sub-step's water_out writes it anew at its start.
"""
import json
import sys
from pathlib import Path

case, rc_in, rc_out = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
rc = json.load(open(case / "couplings" / rc_in))
ops = rc["operators"]
assert ops.get("water_phase", {"map": {"Aerosol.water_out": "Aerosol.water_out_update"}}) == {
    "map": {"Aerosol.water_out": "Aerosol.water_out_update"}}, ops["water_phase"]
ops["water_solid"] = {"map": {"Aerosol.water_out": "Aerosol.water_out_phase"}}
LAST = {"Aerosol.water_out": "Aerosol.water_out_update"}


def edit(seq):
    ids = [n.get("id") for n in seq]
    if "mesa_phase" in ids:
        i = ids.index("mesa_phase")
        mp = seq[i]
        assert mp["method"]["relax"] and mp["method"].get("on_maxiter") == "accept"
        if mp["method"]["relax"].get("last_pass") == LAST:
            return True
        assert ids[i + 1] == "water_phase", ids
        mp["method"]["relax"]["last_pass"] = dict(LAST)
        del seq[i + 1]
        return True
    for n in seq:
        for sub in ([n["sequence"]] if "sequence" in n else []) + ([n["subcycle"]["sequence"]] if "subcycle" in n else []):
            if edit(sub):
                if n.get("id") == "astem_substeps":
                    seq[:] = [m for m in seq if m.get("id") != "water_solid"]
                    seq.insert(seq.index(n) + 1, {"id": "water_solid", "map": "water_solid"})
                return True
    return False


assert edit(rc["schedule"]["sequence"]), "no mesa_phase node"
if '"map": "water_phase"' not in json.dumps(rc["schedule"]):
    ops.pop("water_phase", None)
tag = "add_mesa_lag_water.py"
if tag not in rc.get("description", ""):
    rc["description"] = rc.get("description", "") + (
        f" 2026-12-10 (run_configs/{tag}): the stored water after the post-sub-step MESA update is formed at the "
        "salts of MESA's last evaluation, as mesa_ptc leaves water_a when it reaches nmax_mesa (one update behind): "
        "mesa_phase's relax last_pass sets Aerosol.water_out from Aerosol.water_out_update at the iterate each "
        "section's last pass started from (EarthSciIntegrator D221), in place of the map water_phase; "
        "water_solid runs once after the sub-steps.")
json.dump(rc, open(case / "couplings" / rc_out, "w"), indent=1)
open(case / "couplings" / rc_out, "a").write("\n")
print("wrote", case / "couplings" / rc_out)
