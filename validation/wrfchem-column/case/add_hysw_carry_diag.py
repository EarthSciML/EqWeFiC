#!/usr/bin/env python3
"""Case-only (multi-step comparison case, like Aerosol.water_out): our own stored hysteresis water, carried between
steps in a free run instead of WRF-Chem's (idempotent; after add_water_transfer_diag.py).

usage: add_hysw_carry_diag.py <case> <in run.json> <out run.json>

WRF-Chem stores the hysteresis-leg water in rsub (hyswptr_aer). At the end of mosaic_dynamic_solver it sets
water_a_hyst = water_a_up (aerosol_water_up, the ZSR water of the total electrolytes at water activity 0.6) on the
upper leg and 0 on the lower leg; section moving and coagulation then carry it with the particles, and the next
step's aerosol_phase_state reads it to choose the leg (upper when water_a_hyst > 0.5 water_a_up). The leg at the end
of ASTEM is the one the last aerosol_phase_state call stored before the sub-steps: in the sub-step loop an upper-leg
section only deliquesces (do_full_deliquescence) and a lower-leg one never rises (MESA_PTC and adjust_solid_aerosol
only set the lower leg), so it is Aerosol.phase_jhyst_stored.

Here Aerosol.hysw (the parameter ASTEM reads) was WRF-Chem's start-of-step value in every step, free runs included.

Edits (case copies only):
  eqatmchem_scm_aerosol.esm  Aerosol.water_up_end <- ZsrUp.water, a second mount of aerosol_water_zsr.esm at water
                             activity 0.6 on FormElec's electrolytes: aerosol_water_up of electrolyte(:, jtotal) as
                             ASTEM's last sub-step formed it (form_electrolytes, acids kept). Ps.water_up is NOT that:
                             Ps reads conform_electrolytes' electrolytes, which degas the leftover HNO3 and HCl, so it
                             is 2-3% low near the surface and up to 16% low at levels 11-17 at step 364;Aerosol.hysw_end = water_up_end/conv2a on the
                             stored upper leg, else 0; Aerosol.hysw_out (a state: D(hysw_out) = dhysw_ms +
                             dhysw_coag, section moving's and coagulation's transfer of the eleventh quantity);
                             AerChem.hysw <- Aerosol.hysw_out (was Aerosol.hysw), so section moving and coagulation
                             carry the stored value.
  run config                 map hysw_store (Aerosol.hysw_out := Aerosol.hysw_end) right after the ASTEM call,
                             before section moving.
The driver (msrun.py, MSRUN_CARRY_HYSW=1) starts each step's Aerosol.hysw and Aerosol.hysw_out from the carried
value: WRF-Chem's start-of-step value in a reset run and at a free run's first step, then our end value plus WRF-Chem's
between-step increment.
"""
import json
import sys
from pathlib import Path

C = Path(sys.argv[1]) / "couplings"
p = C / "eqatmchem_scm_aerosol.esm"
d = json.load(open(p))
a = d["models"]["Aerosol"]
V = a["variables"]
assert "dq_coag_all" in V and "water_out" in V, "needs add_water_transfer_diag.py"
ix = lambda *x: {"op": "index", "args": list(x)}
faq = lambda e: {"op": "faq", "output_idx": ["k", "b"], "args": [],
                 "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}}, "expr": e}
V["water_up_end"] = {"type": "parameter", "units": V["water_hyst"].get("units", "kg/m^3"), "shape": ["lev", "bin"], "default": 0.0,
                     "description": "CASE ONLY coupling target: Ps.water_up, aerosol_water_up (the ZSR water of the total "
                                    "electrolytes at water activity 0.6) at the state it is read."}
V["hysw_end"] = {"type": "unknown", "units": "mol/mol", "shape": ["lev", "bin"],
                 "description": "CASE ONLY: the hysteresis water mosaic_dynamic_solver stores at the end of ASTEM, "
                                "water_a_up/conv2a on the stored upper leg (phase_jhyst_stored), else 0."}
V["hysw_out"] = dict(V["water_out"])
V["hysw_out"]["description"] = (
    "DIAGNOSTIC (multi-step comparison case only): the stored hysteresis water, written by the map hysw_store after "
    "ASTEM (hysw_end) and then carried by section moving and coagulation (D(hysw_out) = dhysw_ms + dhysw_coag), as "
    "WRF-Chem carries its rsub hysteresis water. Section moving and coagulation read it (AerChem.hysw).")
V["dhysw_ms"] = {"type": "unknown", "units": "1/s", "shape": ["lev", "bin"],
                 "description": "CASE ONLY: section moving's transfer of the stored hysteresis water (dq_ms, its eleventh quantity)."}
V["dhysw_coag"] = {"type": "unknown", "units": "1/s", "shape": ["lev", "bin"],
                   "description": "CASE ONLY: coagulation's transfer of the stored hysteresis water (dq_coag_all, its eleventh column)."}
names = ("hysw_end", "dhysw_ms", "dhysw_coag")
keep = [e for e in a["equations"] if not (
    e.get("lhs") in names or
    (isinstance(e.get("lhs"), dict) and e["lhs"].get("op") == "D" and e["lhs"]["args"] == ["hysw_out"]))]
keep += [
    {"lhs": "hysw_end", "rhs": faq({"op": "ifelse", "args": [
        {"op": ">", "args": [ix("phase_jhyst_stored", "k", "b"), 0.5]},
        {"op": "/", "args": [ix("water_up_end", "k", "b"), ix("conv2a", "k")]}, 0.0]})},
    {"lhs": "dhysw_ms", "rhs": faq(ix("dq_ms", "k", "b", 11))},
    {"lhs": "dhysw_coag", "rhs": faq(ix("dq_coag_all", "k", "b", 11))},
    {"lhs": {"op": "D", "args": ["hysw_out"], "wrt": "t"}, "rhs": {"op": "+", "args": ["dhysw_ms", "dhysw_coag"]}},
]
a["equations"] = keep
V["aw_up_end"] = {"type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.6000000238418579,
                  "description": "CASE ONLY: the water activity aerosol_water_up evaluates the ZSR water at (0.6, binary32)."}
d["models"]["ZsrUp"] = dict(d["models"]["Zsr"])
cs = [c for c in d["coupling"] if not (c.get("type") == "variable_map" and
                                       (c.get("to") in ("AerChem.hysw", "Aerosol.water_up_end")
                                        or c.get("to", "").startswith("ZsrUp.")))]
cs += [{"type": "variable_map", "from": "Aerosol.hysw_out", "to": "AerChem.hysw", "transform": "param_to_var",
        "description": "case only: the stored hysteresis water section moving and coagulation carry"},
       {"type": "variable_map", "from": "FormElec.elec", "to": "ZsrUp.elec", "transform": "param_to_var",
        "description": "case only: the electrolytes form_electrolytes forms from the state's totals (jtotal on every "
                       "section not all solid, acids kept), as ASTEM's last sub-step leaves electrolyte(:, jtotal)"},
       {"type": "variable_map", "from": "Aerosol.aw_up_end", "to": "ZsrUp.a_w", "transform": "param_to_var",
        "description": "case only: aerosol_water_up's fixed water activity"},
       {"type": "variable_map", "from": "ZsrUp.water", "to": "Aerosol.water_up_end", "transform": "param_to_var",
        "description": "case only: aerosol_water_up (ZSR water of electrolyte(:, jtotal) at 0.6, no organics: ZsrUp.aer_t "
                       "stays 0), for the hysteresis water stored at the end of ASTEM"}]
d["coupling"] = cs
json.dump(d, open(p, "w"), indent=1)

r = json.load(open(C / sys.argv[2]))
r["operators"]["hysw_store"] = {"map": {"Aerosol.hysw_out": "Aerosol.hysw_end"}}
top = r["schedule"]["sequence"]
top[:] = [n for n in top if n.get("id") != "hysw_store"]
i = next(i for i, n in enumerate(top) if n.get("id") == "astem_call")
top.insert(i + 1, {"id": "hysw_store", "map": "hysw_store"})
tag = (" ROUND 8 (2026-12-09, case only): our own stored hysteresis water (Aerosol.hysw_out: hysw_store after ASTEM, "
       "water_a_up/conv2a on the stored upper leg, else 0; carried by section moving and coagulation; msrun.py "
       "MSRUN_CARRY_HYSW=1 carries it between steps).")
if tag not in r.get("description", ""):
    r["description"] = r.get("description", "") + tag
json.dump(r, open(C / sys.argv[3], "w"), indent=1, ensure_ascii=False)
print("ok", C)
