#!/usr/bin/env python3
"""Write the WRF-Chem-rule ASTEM sub-step limit from the routine WRF-Chem compiles for chem_opt = 170 (run-config
edit, in place or to a new file, idempotent).

usage: set_astem_dtmax.py <in WRF-rule run.json> <out run.json> [--check]

chem_opt = 170 (CBMZ_MOSAIC_KPP) runs aerosols_driver -> mosaic_aerchem_driver -> aerchemistry ->
mosaic_dynamic_solver -> ASTEM, all in chem/module_mosaic_therm.F. Its ASTEM_calculate_dtmax (WRF v4.8.0, the
build that wrote the comparison's dumps; the preprocessed module_mosaic_therm.f90 of that build has the same code):

  h_sub_max = 100.0                         ! sec  raz update 4/30/2007
  h_gas_s   = min over iv = 2..ngas_ioa of 0.1 gas(iv) / sum_b max(flux_s(iv,b), 0)   (where that sum > 0)
  h_gas_l   = min over iv = 2..ngas_ioa of alpha_astem / sum_b |phi_volatile_l(iv,b)| kg(iv,b)
              over the bins with integrate(iv,jliquid,b) = mYES                     (where that sum > 0)
  dtmax     = min(dtchem, h_gas_s, h_gas_l, h_sub_max)
alpha_astem = 0.05 (load_mosaic_parameters); ASTEM_semi_volatiles then cuts dtmax to the time left in the call.
MSA (iv = 5) has no solid flux and no liquid integration in ASTEM_semi_volatiles, so iv = 2..4 (HNO3, HCl, NH3)
is the same minimum.

The other MOSAIC in the same source tree, chem/module_mosaic_astem.F (the MOSAIC-2 box code reached through
module_mosaic_aerchem_intr / mosaic_box_aerchemistry, not by chem_opt = 170), has h_sub_max = dtchem/5 and
h_gas_l over max(condensing sum, evaporating sum). That is not the routine this run executes: the ASTEM tape of
the step-364 call (wrf-hcl, analysis/reset_bias/tape_dtmax.py) gives every level's first sub-step from the rule
above to 1.5e-8 relative (levels 1-17 about 40-44 s, level 18 58.4 s, levels 19-59 the whole 60 s step), and the
dtchem/5 rule would give 12 s everywhere.

In the run config: Rates.kg_phi_l is |phi_l| kg where ASTEM integrates the liquid surface (liquid_on), the summand
of sum_kg_phi; Rates.flux_s the solid flux; Rates.gas_bg[k, 1, g] the gas; the limit is formed after the tiny seed
(`after: tiny_seed`) and grouped by level. The seed config (seeds/mx_w.run.json) already has exactly this limit;
--check only verifies that the input's limit is this one and writes nothing.
"""
import json
import sys

args = sys.argv[1:]
check = "--check" in args
args = [a for a in args if a != "--check"]
src = args[0]
dst = None if check else args[1]
H_SUB_MAX = 100.0
ALPHA_ASTEM = 0.05


def op(o, *a):
    return {"op": o, "args": list(a)}


def ix(v, *i):
    return op("index", v, *i)


def bsum(expr):
    return {"op": "faq", "output_idx": [], "args": [], "ranges": {"b": {"from": "bin"}}, "reduce": "+", "expr": expr}


sum_kg_phi = bsum(ix("Rates.kg_phi_l", "k", "b", "g"))
h_l = op("ifelse", op(">", sum_kg_phi, 0.0), op("/", ALPHA_ASTEM, sum_kg_phi), 1e16)
sumflux = bsum(op("max", ix("Rates.flux_s", "k", "b", "g"), 0.0))
h_s = op("ifelse", op(">", sumflux, 0.0), op("/", op("*", 0.1, ix("Rates.gas_bg", "k", 1, "g")), sumflux), 1e16)
LIMIT = {"name": "astem_dtmax",
         "expr": {"op": "faq", "output_idx": ["k"], "args": [], "ranges": {"k": {"from": "lev"}, "g": [2, 4]},
                  "reduce": "min", "expr": op("min", H_SUB_MAX, op("min", h_l, h_s))}}

d = json.load(open(src))


def find(seq):
    for n in seq:
        if n.get("id") == "astem_substeps":
            return n
        for sub in ([n["sequence"]] if "sequence" in n else []) + ([n["subcycle"]["sequence"]] if "sequence" in n.get("subcycle", {}) else []):
            r = find(sub)
            if r:
                return r
    return None


n = find(d["schedule"]["sequence"])
assert n is not None, "no astem_substeps"
lim = [x for x in n.get("limits", []) if x.get("name") == "astem_dtmax"]
assert len(lim) == 1, n.get("limits")
if check:
    same = lim[0] == LIMIT
    print(src, "limit is ASTEM_calculate_dtmax of module_mosaic_therm.F:", same)
    sys.exit(0 if same else 1)
n["limits"][n["limits"].index(lim[0])] = LIMIT
json.dump(d, open(dst, "w"), indent=1)
open(dst, "a").write("\n")
print("wrote", dst)
