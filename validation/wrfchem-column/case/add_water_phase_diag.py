#!/usr/bin/env python3
"""Case-only diagnostic (multi-step comparison case, like Aerosol.water_out): Aerosol.water_out_phase.

usage: add_water_phase_diag.py <case>   (idempotent)

water_out_phase = water_out where Ps.wet (phase_wet) says the section holds liquid, 0 where it is all solid.
A WRF-rule run config (mk_r3_wrf.py) maps it into water_out right after the post-sub-step MESA phase update
(mesa_phase): WRF-Chem's ASTEM_update_phase_eqblm calls adjust_solid_aerosol, which sets water_a = 0, in a
section it turns all solid. Needs EqWeFiC #67's Aerosol.phase_wet.
"""
import json
import sys
from pathlib import Path

p = Path(sys.argv[1]) / "couplings/eqatmchem_scm_aerosol.esm"
d = json.load(open(p))
a = d["models"]["Aerosol"]
assert "water_out" in a["variables"] and "phase_wet" in a["variables"]
a["variables"]["water_out_phase"] = {
    "type": "unknown", "units": "mol/mol", "shape": ["lev", "bin"],
    "description": "DIAGNOSTIC (multi-step comparison case only): water_out where the section holds liquid "
                   "(phase_wet), 0 in an all-solid section (WRF-Chem's adjust_solid_aerosol after "
                   "ASTEM_update_phase_eqblm); a map's source."}
ix = lambda *x: {"op": "index", "args": list(x)}
eq = {"lhs": "water_out_phase", "rhs": {"op": "faq", "output_idx": ["k", "b"], "args": [],
      "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}},
      "expr": {"op": "ifelse", "args": [{"op": ">", "args": [ix("phase_wet", "k", "b"), 0.5]},
                                        ix("water_out", "k", "b"), 0.0]}}}
a["equations"] = [e for e in a["equations"] if e.get("lhs") != "water_out_phase"] + [eq]
json.dump(d, open(p, "w"), indent=2, ensure_ascii=False)
print("ok", p)
