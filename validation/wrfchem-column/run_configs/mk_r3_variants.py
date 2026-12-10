#!/usr/bin/env python3
"""Variants of mk_r3_wrf.py's output (WRF-rule, D200+D201).
usage: mk_r3_variants.py <mx_w.run.json from mk_r3_wrf.py> <out> wp|exact
  wp:    mesa_phase warm_start "previous" (WRF's ASTEM_update_phase_eqblm continues MESA_PTC from the section's
         current solids, module_mosaic_therm.F 6345-6348).
  exact: wp, and the Kelvin pass + MESA solve moved from every sub-step's start to once after conform_nonvol
         (WRF calls aerosol_phase_state only at ASTEM entry, 5086, and at the end of ASTEM_non_volatiles, 8385;
         its sub-step loop runs only the post-sub-step update).
"""
import copy, json, sys
src, dst, mode = sys.argv[1:4]
d = json.load(open(src))
top = d["schedule"]["sequence"]
sub = next(n for n in top if n.get("id") == "astem_substeps")
seq = sub["subcycle"]["sequence"]
next(n for n in seq if n.get("id") == "mesa_phase")["warm_start"] = "previous"
note = " VARIANT wp: mesa_phase warm_start previous."
if mode == "exact":
    moved = [n for n in seq if n.get("map") in ("kelvin_start", "kelvin_pass") or n.get("id") == "mesa_solve"]
    seq[:] = [n for n in seq if n not in moved]
    ic = next(i for i, n in enumerate(top) if n.get("id") == "conform_nonvol")
    top[ic + 1:ic + 1] = moved
    note = (" VARIANT exact: mesa_phase warm_start previous; Kelvin pass + MESA solved once after conform_nonvol "
            "instead of at every sub-step start (WRF's aerosol_phase_state calls).")
d["description"] += note
json.dump(d, open(dst, "w"), indent=1, ensure_ascii=False)
print("ok", dst)
