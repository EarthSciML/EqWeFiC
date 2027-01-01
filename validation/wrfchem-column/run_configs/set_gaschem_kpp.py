#!/usr/bin/env python3
"""The gas-chemistry leaf with WRF-Chem's own KPP settings (WRF-Chem-rule run-config edit, idempotent; 2026-12-11,
method corrected 2026-12-19).

usage: set_gaschem_kpp.py <in WRF-rule run.json> <out run.json>

WRF-Chem (module_kpp_cbmz_mosaic_interface.F) integrates CBM-Z once per grid cell and chemistry step with KPP's
Rosenbrock integrator (the template KPP/kpp/kpp-2.1/int/WRF_conform/rosenbrock.f90). The driver sets every ICNTRL and
RCNTRL to 0, then chem/KPP/inc/kpp_ctrl_default.inc sets ICNTRL(1) = 1 (autonomous: no time derivative),
ICNTRL(3) = 2 (Ros3: three stages, two function evaluations, order 3) and RCNTRL(3) = 0.01 * TIME_END (Hstart 0.6 s
for the 60 s step); rtol = 1e-3 in real*4 (0.0010000000474974513 as a double) and atol = 1 molecule cm-3 for every
species (chem/KPP/module_wkppc_constants.F). The controls left at 0 take KPP's defaults: vector tolerances, Hmin = 0,
Hmax = TIME_END - TIME_START (the whole step), at most 100000 steps, and the step-size rule FacMin 0.2, FacMax 6,
FacRej 0.1 (from the third rejection in a row), FacSafe 0.9, exponent 1/3, no growth right after a rejection,
restarted at every call.

This puts the gaschem leaf in a subcycle grouped by level (one integration per level, as KPP's one per grid cell;
static_block_lu factors each level's matrix over its sparsity pattern in one fixed order without a pivot search, as
KPP's sparse LU does) with
  - alg KPP_Ros3: KPP's Ros3, coefficients and error estimate as rosenbrock.f90's (EarthSciIntegrator's tableau);
  - control.controller "KPP" (EarthSciIntegrator #223, D222): KPP's step-size rule with KPP's factors;
  - control.reltol WRF-Chem's real*4 1e-3, abstol 1, dt0 0.6 s;
  - control.maxiters 100000, KPP's Max_no_steps. Both count every attempted step, rejected ones included. KPP tests
    the count before each new step and on failure returns its partial state, which WRF-Chem uses without a check;
    the integrator tests it before every attempt and stops the run. Neither limit is near: in the chem-column
    example's 430 steps WRF-Chem takes at most 1942 steps over one column's 59 integrations of a chemistry step (33
    per level on average), so no single integration comes within a factor 50 of the limit.
  - no dtmin and no dtmax: the integrator's defaults are KPP's (no lower bound; the upper bound is the interval
    integrated, here the 60 s chemistry step, as KPP's Hmax = TIME_END - TIME_START).
Before 2026-12-19 the leaf ran KPP_Rodas3 (four stages, order 3, ICNTRL(3) = 4), on a misreading of WRF-Chem's
setting. Before 2026-12-11 the leaf ran the whole column under one PI controller (OrdinaryDiffEq's constants) whose
state carried over between steps, at rtol 0.001 in double.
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
            leaf = dict(n, alg="KPP_Ros3")
            leaf["control"] = dict(leaf.get("control", {}), reltol=RTOL32, abstol=1.0, dt0=0.6, controller="KPP",
                                   maxiters=100000)
            leaf["linsolve"] = "static_block_lu"
            seq[i] = {"id": "gaschem_levels", "subcycle": leaf, "limits": [{"max": 60}], "group": ["lev"]}
            return True
        if "sequence" in n and edit(n["sequence"]):
            return True
    return False


assert edit(d["schedule"]["sequence"]), "no gaschem leaf"
if "set_gaschem_kpp.py" not in d.get("description", ""):
    d["description"] = d.get("description", "") + (
        " set_gaschem_kpp.py: the gaschem leaf per level with WRF-Chem's KPP settings (KPP's Ros3, controller KPP, "
        "Hstart 0.6 s, real*4 rtol 1e-3, atol 1, at most 100000 steps).")
json.dump(d, open(dst, "w"), indent=1)
