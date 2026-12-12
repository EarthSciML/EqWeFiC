#!/usr/bin/env python3
"""CBM-Z's peroxy-dependent rate coefficients once per gas-chemistry call (WRF-Chem-rule run-config edit,
idempotent; 2026-12-10).

usage: add_peroxy_hold.py <in WRF-rule run.json> <out run.json>

Ten CBM-Z rate coefficients (k_R127..k_R136, the lumped peroxy-peroxy reactions) depend on the ten peroxy radicals'
concentrations. WRF-Chem's KPP interface (module_kpp_cbmz_mosaic_interface.F) calls Update_RCONST once per grid cell
and chemistry step, before INTEGRATE, so those coefficients stay at the step's entry values for the whole 60 s
integration. EqWeFiC #83 reads the entry values from the states CBMZColumn.<X>_call when
CBMZRateConstants.peroxy_per_call = 1 (set_case_mode.py wrf-chem). This adds the map peroxy_hold
(CBMZColumn.<X>_call <- CBMZColumn.<X>_now) right before the gaschem leaf.

Without it the coefficients followed the state during the step: the reset runs' lumped peroxy radical RO2 was off by
0.09 of WRF-Chem's step change, the PAR loss operator by 0.05, acetylperoxy by 0.03 (README, gas-phase chemistry).
"""
import json
import sys

PEROXY = ["CH3O2", "ETHP", "RO2", "C2O3", "ANO2", "NAP", "ISOPP", "ISOPN", "ISOPO2", "XO2"]
src, dst = sys.argv[1], sys.argv[2]
d = json.load(open(src))
d["operators"]["peroxy_hold"] = {"map": {f"CBMZColumn.{x}_call": f"CBMZColumn.{x}_now" for x in PEROXY}}


def insert(seq):
    for i, n in enumerate(seq):
        if n.get("id") == "peroxy_hold":
            return True
        if n.get("leaf") == "gaschem":
            seq.insert(i, {"id": "peroxy_hold", "map": "peroxy_hold"})
            return True
        if "sequence" in n and insert(n["sequence"]):
            return True
    return False


assert insert(d["schedule"]["sequence"]), "no gaschem leaf"
if "add_peroxy_hold.py" not in d.get("description", ""):
    d["description"] = d.get("description", "") + (
        " 2026-12-10 (run_configs/add_peroxy_hold.py): CBM-Z's ten peroxy-dependent rate coefficients from the "
        "peroxy radicals at the gas-chemistry call's entry (map peroxy_hold before gaschem; "
        "CBMZRateConstants.peroxy_per_call = 1), as WRF-Chem's KPP interface forms RCONST once per chemistry step.")
json.dump(d, open(dst, "w"), indent=1)
open(dst, "a").write("\n")
print("wrote", dst)
