#!/usr/bin/env python3
"""Section moving reads the growth over WRF-Chem's whole ASTEM call (case-only run-config edit, idempotent).

usage: mk_r7_growth.py <in WRF-rule run.json> <out run.json>

WRF-Chem's move_sections moves particles by the growth from drymass_pregrow to drymass_aftgrow
(module_mosaic_movesect.F). mosaic_dynamic_solver saves drymass_pregrow (save_pregrow_props) right after the entry
conform_electrolytes and before astem (module_mosaic_therm.F), so the growth includes everything astem does:
ASTEM_non_volatiles (sulfuric acid and MSA condensation, and the ammonia that condenses with them), its closing
conform_electrolytes, and the semi-volatile sub-steps.

mk_r3_wrf.py moved the non-volatile stage out of the ASTEM subcycle (as its own once-per-step leaf `nonvol`, then
`conform_nonvol`), but section moving's `uses_increment` still read the increment of `astem_substeps` alone, so
the sulfate growth of the non-volatile stage no longer moved particles between sections (at levels 1-6 the
smallest section kept about 2.5e-3 of its mass per step that WRF-Chem moves into section 2).

Edit: the nodes from the one after `conform_entry` through `astem_substeps` (entry Kelvin passes and MESA, nonvol,
conform_nonvol, the sub-step Kelvin passes and MESA, jhyst_store, astem_substeps) become one nested sequence
`astem_call`, and section moving reads its increment of Aerosol.r. The nodes and their order are unchanged; the
entry solves and maps in it change no Aerosol.r, so the increment is astem's.
"""
import json
import sys

src, dst = sys.argv[1], sys.argv[2]
d = json.load(open(src))
top = d["schedule"]["sequence"]
if not any(n.get("id") == "astem_call" for n in top):
    ic = next(i for i, n in enumerate(top) if n.get("id") == "conform_entry")
    ia = next(i for i, n in enumerate(top) if n.get("id") == "astem_substeps")
    top[ic + 1:ia + 1] = [{"id": "astem_call", "sequence": top[ic + 1:ia + 1]}]
sm = next(n for n in top if n.get("id") == "section_moving")
assert sm["uses_increment"] == [{"from": "astem_substeps", "states": {"Aerosol.r_grown": "Aerosol.r"}}] or \
    sm["uses_increment"] == [{"from": "astem_call", "states": {"Aerosol.r_grown": "Aerosol.r"}}], sm["uses_increment"]
sm["uses_increment"] = [{"from": "astem_call", "states": {"Aerosol.r_grown": "Aerosol.r"}}]
tag = " ROUND 7 (2026-12-09): section moving reads the growth over the whole ASTEM call (astem_call: from after the entry conform through the sub-steps, the non-volatile stage included), as move_sections reads drymass_pregrow, saved before astem."
if tag not in d.get("description", ""):
    d["description"] = d.get("description", "") + tag
json.dump(d, open(dst, "w"), indent=1, ensure_ascii=False)
print("ok", dst)
