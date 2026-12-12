#!/usr/bin/env python3
"""Case-only diagnostic (multi-step comparison case, like Aerosol.water_out): Aerosol.water_out_update.

usage: add_water_update_diag.py <case>   (idempotent)

The stored water after WRF-Chem's phase update (ASTEM_semi_volatiles 6015-6025, ASTEM_update_phase_eqblm):
0 where the section is all solid (adjust_solid_aerosol); on the upper hysteresis leg the update only calls
do_full_deliquescence, which leaves water_a at the sub-step start's compute_activities (water_out, written after
tiny_seed); elsewhere MESA_PTC's last mesa_flux_salt -> compute_activities, i.e. the ZSR water at the updated
phase (water_rsub_zsr). A WRF-rule config (mk_r4_restart.py rsh) maps it into water_out right after mesa_phase.
Needs Aerosol.water_out, phase_wet, water_rsub_zsr (EqWeFiC #67).
"""
import json, sys
from pathlib import Path
p = Path(sys.argv[1]) / "couplings/eqatmchem_scm_aerosol.esm"
d = json.load(open(p)); a = d["models"]["Aerosol"]
assert all(v in a["variables"] for v in ("water_out", "phase_wet", "water_rsub_zsr"))
# the stored hysteresis leg the update reads (EqWeFiC update-phase-wrf-logic) where the model has it
JH = "phase_jhyst_stored" if "phase_jhyst_stored" in a["variables"] else "phase_jhyst"
a["variables"]["phase_jhyst"] = {"type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
    "description": "CASE-ONLY coupling target: Ps.jhyst, 1 on the upper hysteresis leg (all liquid)."}
ix = lambda *x: {"op": "index", "args": list(x)}
a["variables"]["water_out_update"] = {"type": "unknown", "units": "mol/mol", "shape": ["lev", "bin"],
    "description": "DIAGNOSTIC (case only): the stored water after ASTEM's phase update: 0 where the section is all "
                   "solid; on the upper hysteresis leg water_out (the sub-step start's), the update only deliquescing; "
                   "elsewhere the water at the updated phase (water_rsub_zsr), MESA_PTC's last compute_activities."}
a["equations"] = [e for e in a["equations"] if e.get("lhs") != "water_out_update"] + [{"lhs": "water_out_update", "rhs": {
    "op": "faq", "output_idx": ["k", "b"], "args": [], "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}},
    "expr": {"op": "ifelse", "args": [{"op": ">", "args": [ix("phase_wet", "k", "b"), 0.5]},
             {"op": "ifelse", "args": [{"op": ">", "args": [ix(JH, "k", "b"), 0.5]},
                                       ix("water_out", "k", "b"), ix("water_rsub_zsr", "k", "b")]}, 0.0]}}}]
d["coupling"] = [c for c in d["coupling"] if c.get("to") != "Aerosol.phase_jhyst"] + [
    {"type": "variable_map", "from": "Ps.jhyst", "to": "Aerosol.phase_jhyst", "transform": "param_to_var",
     "description": "case-only water diagnostic"}]
json.dump(d, open(p, "w"), indent=1)
print("ok", p)
