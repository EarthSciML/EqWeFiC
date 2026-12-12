#!/usr/bin/env python3
"""WRF-Chem's own phase-update tests and held phase in the ASTEM sub-steps, on mk_r4_restart.py's `rsh` config.
usage: mk_r5_update.py <mx_w_rshf.run.json> <out>
Needs EqWeFiC update-phase-wrf-logic (add_update_phase_logic.py: Ps.path_update, path_held, jhyst_stored,
path_release; Aerosol.phase_path_held, phase_jhyst_stored).
  phase_release (Aerosol.phase_path_held <- Ps.path_release, 0) at ASTEM's entry, before the entry Kelvin pass:
      aerosol_phase_state decides the phase afresh there (module_mosaic_therm.F 5086, 8385).
  jhyst_store (Aerosol.phase_jhyst_stored <- Ps.jhyst) right after mesa_solve, the last aerosol_phase_state before
      the sub-steps: the hysteresis leg it stores (jhyst_leg).
  phase_update (Aerosol.phase_path_held <- Ps.path_update) in each sub-step right before mesa_phase: the update's
      branch (ASTEM_update_phase_eqblm's tests, or do_full_deliquescence on the stored upper leg), held for the MESA
      re-solve's gate and the next sub-step (WRF keeps jaerosolstate).
"""
import json, sys
src, dst = sys.argv[1:3]
d = json.load(open(src))
ops = d["operators"]
ops["phase_release"] = {"map": {"Aerosol.phase_path_held": "Ps.path_release"}}
ops["jhyst_store"] = {"map": {"Aerosol.phase_jhyst_stored": "Ps.jhyst"}}
ops["phase_update"] = {"map": {"Aerosol.phase_path_held": "Ps.path_update"}}
top = d["schedule"]["sequence"]
ids = ("phase_release", "jhyst_store", "phase_update")
top[:] = [n for n in top if n.get("id") not in ids]
i = next(i for i, n in enumerate(top) if n.get("id") == "kelvin_start_entry")
top.insert(i, {"id": "phase_release", "map": "phase_release"})
i = next(i for i, n in enumerate(top) if n.get("id") == "mesa_solve")
top.insert(i + 1, {"id": "jhyst_store", "map": "jhyst_store"})
sub = next(n for n in top if n.get("id") == "astem_substeps")
seq = sub["subcycle"]["sequence"]
seq[:] = [n for n in seq if n.get("id") not in ids]
i = next(i for i, n in enumerate(seq) if n.get("id") == "mesa_phase")
seq.insert(i, {"id": "phase_update", "map": "phase_update"})
d["description"] += (" ROUND 5 (2026-12-08): the post-sub-step phase update with WRF-Chem's own tests (stored hysteresis "
                      "leg, ambient water activity, no crystallization test; Ps.path_update) and its branch held for the "
                      "next sub-step (maps phase_release at ASTEM's entry, jhyst_store after mesa_solve, phase_update "
                      "before mesa_phase).")
json.dump(d, open(dst, "w"), indent=1, ensure_ascii=False)
print("ok", dst, [n.get("id") or n.get("leaf") for n in seq])
