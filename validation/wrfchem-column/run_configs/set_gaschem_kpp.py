#!/usr/bin/env python3
"""The gas-chemistry leaf with WRF-Chem's own KPP settings (WRF-Chem-rule run-config edit, idempotent; 2026-12-11).

usage: set_gaschem_kpp.py <in WRF-rule run.json> <out run.json>

WRF-Chem (module_kpp_cbmz_mosaic_interface.F) integrates CBM-Z with KPP's Rodas3 once per grid cell and chemistry
step, with rtol = 1e-3 in real*4 (0.0010000000474974513 as a double), atol = 1 molecule cm-3, Hstart = 0.6 s
(RCNTRL(3)), Hmin = 0, Hmax = the step, and KPP's own step-size rule (rosenbrock.f90: an I controller with exponent
1/ros_ELO, factors in [0.2, 6], no growth right after a rejection, 0.1 from the third rejection in a row), restarted
at every call. This puts the gaschem leaf in a subcycle grouped by level (one integration per level, as KPP's one
per grid cell; dense_lu factors each level's 64 x 64 block) with controller "KPP" (EarthSciIntegrator #223, D222) and
WRF-Chem's real*4 rtol. Before this the leaf ran the whole column under one PI controller (OrdinaryDiffEq's
constants) whose state carried over between steps, at rtol 0.001 in double.
"""
import json
import sys

RTOL32 = 0.0010000000474974513   # float(numpy.float32(1e-3)), WRF-Chem's rtol
src, dst = sys.argv[1], sys.argv[2]
d = json.load(open(src))


def edit(seq):
    for i, n in enumerate(seq):
        if n.get("id") == "gaschem_levels":
            return True
        if n.get("leaf") == "gaschem":
            leaf = dict(n)
            leaf["control"] = dict(leaf.get("control", {}), reltol=RTOL32, abstol=1.0, dt0=0.6, controller="KPP")
            leaf["linsolve"] = "dense_lu"
            seq[i] = {"id": "gaschem_levels", "subcycle": leaf, "limits": [{"max": 60}], "group": ["lev"]}
            return True
        if "sequence" in n and edit(n["sequence"]):
            return True
    return False


assert edit(d["schedule"]["sequence"]), "no gaschem leaf"
if "set_gaschem_kpp.py" not in d.get("description", ""):
    d["description"] = d.get("description", "") + (
        " set_gaschem_kpp.py: the gaschem leaf per level with WRF-Chem's KPP settings (controller KPP, Hstart 0.6 s, "
        "real*4 rtol 1e-3, atol 1).")
json.dump(d, open(dst, "w"), indent=1)
