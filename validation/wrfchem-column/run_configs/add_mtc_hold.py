#!/usr/bin/env python3
"""ASTEM's mass-transfer coefficients once per ASTEM call (WRF-Chem-rule run-config edit, idempotent; 2026-12-10).

usage: add_mtc_hold.py <in WRF-rule run.json> <out run.json>

WRF-Chem's ASTEM (module_mosaic_astem.F) calls aerosolmtc once per call, after the opening aerosol_phase_state /
calc_dry_n_wet_aerosol_props pass and before ASTEM_non_volatiles, and keeps those kg for the non-volatile stage and
every semi-volatile sub-step. EqWeFiC #82 reads the diameter kg are formed from as Aerosol.dp_wet_call when
Aerosol.mtc_per_call = 1 (set_case_mode.py wrf-chem). This adds the map mtc_hold (Aerosol.dp_wet_call <-
Aerosol.dp_wet) right after the entry MESA solve (mesa_entry), the point of WRF-Chem's aerosolmtc call.

Without it the kg followed the state from sub-step to sub-step: by the end of a step section 1's kg were about 1%
larger than WRF-Chem's, which left a systematic ammonium and nitrate bias in the reset runs (see README, round 10).
"""
import json
import sys

src, dst = sys.argv[1], sys.argv[2]
d = json.load(open(src))
d["operators"]["mtc_hold"] = {"map": {"Aerosol.dp_wet_call": "Aerosol.dp_wet"}}


def insert(seq):
    for i, n in enumerate(seq):
        if n.get("id") == "mtc_hold":
            return True
        if n.get("id") == "mesa_entry":
            seq.insert(i + 1, {"id": "mtc_hold", "map": "mtc_hold"})
            return True
        if "sequence" in n and insert(n["sequence"]):
            return True
    return False


assert insert(d["schedule"]["sequence"]), "no mesa_entry node (a WRF-Chem-rule config from mk_r3_wrf.py is needed)"
if "add_mtc_hold.py" not in d.get("description", ""):
    d["description"] = d.get("description", "") + (
        " 2026-12-10 (run_configs/add_mtc_hold.py): ASTEM's mass-transfer coefficients from the wet diameter held at "
        "the ASTEM call's entry (map mtc_hold after mesa_entry; Aerosol.mtc_per_call = 1), as WRF-Chem calls "
        "aerosolmtc once per ASTEM call.")
json.dump(d, open(dst, "w"), indent=1)
open(dst, "a").write("\n")
print("wrote", dst)
