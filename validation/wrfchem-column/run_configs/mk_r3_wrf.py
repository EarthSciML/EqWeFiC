#!/usr/bin/env python3
"""WRF-Chem's exact ASTEM schedule (EarthSciIntegrator D200 + D201) from a WRF-rule config that already holds the
edits of EqWeFiC #65 (form_elec), #68/#69 (nonvol, per-gas astem leaf) and #67 (Kelvin pass maps, D200 mapped).

usage: mk_r3_wrf.py <in WRF-rule run.json> <out run.json>

Order (module_mosaic_therm.F mosaic_dynamic_solver / ASTEM / ASTEM_non_volatiles / ASTEM_semi_volatiles):
  ... gaschem, conform_entry (mosaic_dynamic_solver's conform_electrolytes),
  Kelvin pass maps + MESA solve at entry (ASTEM's aerosol_phase_state before integration),
  nonvol once per step (ForwardEuler, dt step, NonVol.dt_nv bound to the node: ASTEM_non_volatiles over dtchem),
  conform_nonvol (ASTEM_non_volatiles' closing conform_electrolytes; its aerosol_phase_state is the first
  sub-step's Kelvin/MESA),
  astem_substeps: Kelvin pass maps, MESA, tiny_seed, water_out, astem (per-gas ForwardEuler), form_electrolytes,
  mesa_phase (ASTEM_update_phase_eqblm: the MESA phase state re-solved after the sub-step, D201),
  water_phase (the stored water zeroed where that update leaves the section all solid: adjust_solid_aerosol),
  then section moving, nucleation.
NOTE (2026-12-09): apply mk_r7_growth.py afterwards. This script takes nonvol out of the ASTEM subcycle, but section
moving's uses_increment still reads astem_substeps only, which drops the non-volatile growth from section moving.
"""
import copy
import json
import sys

src, dst = sys.argv[1], sys.argv[2]
d = json.load(open(src))
ops = d["operators"]
assert ops["kelvin"].get("mapped") == ["Kelvin.aw"], "needs add_kelvin_pass_nodes.py --mode wrf (D200)"
ops["water_phase"] = {"map": {"Aerosol.water_out": "Aerosol.water_out_phase"}}
top = d["schedule"]["sequence"]
ic = next(i for i, n in enumerate(top) if n.get("id") == "conform_entry")
sub = next(n for n in top if n.get("id") == "astem_substeps")
seq = sub["subcycle"]["sequence"]
mesa = next(n for n in seq if n.get("solve") == "mesa")
nonvol = next(n for n in seq if n.get("id") == "nonvol")
seq.remove(nonvol)
mesa.setdefault("id", "mesa_solve")
kel = [n for n in seq if n.get("map") in ("kelvin_start", "kelvin_pass")]
entry = []
for n in kel:
    e = dict(n)
    e["id"] = n["id"].replace("kelvin_start", "kelvin_start_entry").replace("kelvin_pass_", "kelvin_entry_")
    entry.append(e)
me = copy.deepcopy(mesa)
me["id"] = "mesa_entry"
entry += [me, nonvol, {"id": "conform_nonvol", "map": "conform"}]
top[ic + 1:ic + 1] = entry
iform = next(i for i, n in enumerate(seq) if n.get("id") == "form_electrolytes")
mp = copy.deepcopy(mesa)
mp["id"] = "mesa_phase"
seq[iform + 1:iform + 1] = [mp, {"id": "water_phase", "map": "water_phase"}]
d["description"] = d.get("description", "") + (
    " ROUND 3 (2026-12-08, EarthSciIntegrator D200+D201+bind_dt): WRF-Chem's exact ASTEM order: conform, Kelvin "
    "pass and MESA at entry, the non-volatile stage once per step (ForwardEuler over the step, NonVol.dt_nv bound), "
    "conform again, then the ASTEM sub-steps, each ending with the MESA phase update (mesa_phase, a re-solve of the "
    "mesa operator, D201) and the stored water zeroed where it leaves a section all solid (water_phase).")
json.dump(d, open(dst, "w"), indent=1, ensure_ascii=False)
print("ok", dst)
