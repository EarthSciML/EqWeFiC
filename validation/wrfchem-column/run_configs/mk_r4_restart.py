#!/usr/bin/env python3
"""WRF-Chem's restart of the post-sub-step MESA phase update, on mk_r3_variants.py's `exact` config.
usage: mk_r4_restart.py <mx_w_exact.run.json> <out> rs|rsw|rsh
Needs the model edits of EqWeFiC mesa-update-restart (add_mesa_update_restart.py: Aerosol.phase_solid_sub,
Mesa.deliquesce, Mesa.e_salt_update) and EarthSciIntegrator D207 (`seeded`).
  rs:  map phase_jsolid (Aerosol.phase_solid_sub <- Rates.route_solid) right after tiny_seed, i.e. at the state
       the sub-step's fluxes are formed at (WRF's jphase from ASTEM_flux); map mesa_restart
       (Mesa.e_salt <- Mesa.e_salt_update) right before mesa_phase; mesa lists Mesa.e_salt in `seeded`.
       ASTEM_update_phase_eqblm (module_mosaic_therm.F 6343-6349): a section the sub-step integrated as all
       solid is fully deliquesced before MESA_PTC; any other starts from its current solids (warm start).
  rsw: rs, and the stored water written after the phase update instead of at the sub-step's start:
       water_out <- Aerosol.water_rsub_zsr right after mesa_phase (WRF's water_a after ASTEM is the last
       compute_activities, inside the update's MESA_PTC; 0 where the update leaves the section all solid,
       which water_rsub_zsr's phase_wet gate gives); the water_out node after tiny_seed and water_phase dropped.
  rsh: rs, and water_phase writes Aerosol.water_out_update (add_water_update_diag.py, case only) instead of
       water_out_phase: 0 if all solid, the sub-step start's water on the upper hysteresis leg (the update only
       deliquesces there), else the water at the updated phase. The chosen WRF-rule config (2026-12-08).
"""
import json, sys
src, dst, mode = sys.argv[1:4]
d = json.load(open(src))
ops = d["operators"]
ops["mesa"]["seeded"] = ["Mesa.e_salt"]
ops["phase_jsolid"] = {"map": {"Aerosol.phase_solid_sub": "Rates.route_solid"}}
ops["mesa_restart"] = {"map": {"Mesa.e_salt": "Mesa.e_salt_update"}}
sub = next(n for n in d["schedule"]["sequence"] if n.get("id") == "astem_substeps")
seq = sub["subcycle"]["sequence"]
seq[:] = [n for n in seq if n.get("id") not in ("phase_jsolid", "mesa_restart")]
i = next(i for i, n in enumerate(seq) if n.get("id") == "tiny_seed")
seq.insert(i + 1, {"id": "phase_jsolid", "map": "phase_jsolid"})
i = next(i for i, n in enumerate(seq) if n.get("id") == "mesa_phase")
seq.insert(i, {"id": "mesa_restart", "map": "mesa_restart"})
note = (" ROUND 4 rs: the post-sub-step MESA update restarts from no soluble solid where the sub-step integrated the "
        "section as all solid (phase_jsolid map after tiny_seed, mesa_restart map before mesa_phase, mesa seeded "
        "Mesa.e_salt, D207), as ASTEM_update_phase_eqblm's do_full_deliquescence.")
if mode == "rsw":
    seq[:] = [n for n in seq if n.get("id") not in ("water_out", "water_phase")]
    ops.pop("water_phase", None)
    ops["water_diag"] = {"map": {"Aerosol.water_out": "Aerosol.water_rsub_zsr"}}
    i = next(i for i, n in enumerate(seq) if n.get("id") == "mesa_phase")
    seq.insert(i + 1, {"id": "water_out", "map": "water_diag"})
    # the end-of-step water map, if any outside the subcycle, must not override it
    assert not any(n.get("map") == "water_diag" for n in d["schedule"]["sequence"])
    note += (" rsw: the stored water written right after the phase update (water_out <- water_rsub_zsr after "
             "mesa_phase), WRF's water_a after the update's MESA_PTC.")
elif mode == "rsh":
    ops["water_phase"] = {"map": {"Aerosol.water_out": "Aerosol.water_out_update"}}
    note += (" rsh: water_phase writes water_out_update (upper leg keeps the sub-step start's water, else the water "
             "after the update, 0 if all solid).")
else:
    assert mode == "rs"
d["description"] += note
json.dump(d, open(dst, "w"), indent=1, ensure_ascii=False)
print("ok", dst, [n.get("id") or n.get("leaf") for n in seq])
