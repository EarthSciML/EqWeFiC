#!/usr/bin/env python3
"""Case-only (multi-step comparison case, like Aerosol.water_out): new particle formation adds water to the stored
aerosol water, as WRF-Chem's mosaic_newnuc_1clm does.

usage: add_water_nuc_diag.py <case>   (idempotent; after add_water_transfer_diag.py)

WRF-Chem's nucleation (module_mosaic_newnuc.F, mosaic_newnuc_1clm, after it adds qso4a_del, qnh4a_del and
qnuma_del to the section the new particles enter) also adds water to that section's stored rsub water:

    if (rh_box > 0.10):  aw   = min(rh_box, 0.98)
                         duma = a1 + aw (a2 + aw (a3 + aw (a4 + aw (a5 + aw a6))))   aw < 0.97
                              = 1 / (1 + 55.509 / max(-b log(aw), 0.5))               aw >= 0.97
                         duma = max(duma, 0.01)
                         water += qso4a_del (1 - duma) / duma

with MOSAIC's ZSR fit for NH4HSO4 (a1..a6 = 1.15510, -3.20815, 2.71141, 2.01155, -4.71014, 2.04616;
b = 29.4779; rh_box = relhumclm). The dumps of steps 364-413 (rsub_therm to rsub_newnuc) show it: at level 18,
section 1 it adds about 1% to the stored water each step, which was the largest part of the reset runs' aerosol
water bias (-0.026 of WRF-Chem's step change of -0.037). The case's stored water Aerosol.water_out had no
nucleation term.

Edits (case copies only), eqatmchem_scm_aerosol.esm:
  Aerosol.rh_nuc (parameter) <- Host.relhum (relhumclm, the source of AerChem.rh); Aerosol.dwater_nuc = the formula above with
  qso4a_del / dt_nuc = AerChem.dr_nuc[:, :, sulfate] (nucleation's sulfate tendency, nonzero only in the section new
  particles enter); D(water_out) gains + dwater_nuc. The nucleation leaf (components Nucleation, Host) carries the
  term, as it carries dr_nuc; no run-config change.
"""
import json
import sys
from pathlib import Path

C = Path(sys.argv[1]) / "couplings"
A_ZSR = [1.15510, -3.20815, 2.71141, 2.01155, -4.71014, 2.04616]
B_ZSR = 29.4779


def op(o, *a):
    return {"op": o, "args": list(a)}


def ix(v, *i):
    return op("index", v, *i)


def faq(e):
    return {"op": "faq", "output_idx": ["k", "b"], "args": [],
            "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}}, "expr": e}


def aerosol(d):
    a = d["models"]["Aerosol"]
    V = a["variables"]
    assert "dwater_ms" in V, "run add_water_transfer_diag.py first"
    V["rh_nuc"] = {"type": "parameter", "units": "1", "shape": ["lev"], "default": 0.5,
                   "description": "CASE ONLY coupling target: Host.relhum (relhumclm, as AerChem.rh), the relative humidity "
                                  "mosaic_newnuc_1clm forms the new particles' water at."}
    V["dwater_nuc"] = {"type": "unknown", "units": "1/s", "shape": ["lev", "bin"],
                       "description": "CASE ONLY: the water nucleation adds to the stored water "
                                      "(mosaic_newnuc_1clm: qso4a_del (1 - duma)/duma, MOSAIC's NH4HSO4 ZSR "
                                      "water at aw = min(rh, 0.98), where rh > 0.10), per second of dt_nuc."}
    aw = op("min", ix("rh_nuc", "k"), 0.98)
    poly = A_ZSR[-1]
    for c in reversed(A_ZSR[:-1]):
        poly = op("+", c, op("*", aw, poly))
    molal = op("max", op("*", -B_ZSR, op("log", aw)), 0.5)
    high = op("/", 1.0, op("+", 1.0, op("/", 55.509, molal)))
    duma = op("max", op("ifelse", op("<", aw, 0.97), poly, high), 0.01)
    dumc = op("/", op("-", 1.0, duma), duma)
    rhs = faq(op("ifelse", op(">", ix("rh_nuc", "k"), 0.10),
                 op("*", ix("dr_nuc", "k", "b", 1), dumc), 0.0))
    eqs = [e for e in a["equations"] if e.get("lhs") != "dwater_nuc"]
    eqs.append({"lhs": "dwater_nuc", "rhs": rhs})
    for e in eqs:
        lhs = e.get("lhs")
        if isinstance(lhs, dict) and lhs.get("op") == "D" and lhs["args"] == ["water_out"]:
            terms = e["rhs"]["args"] if e["rhs"].get("op") == "+" else [e["rhs"]]
            if "dwater_nuc" not in terms:
                terms = terms + ["dwater_nuc"]
            e["rhs"] = {"op": "+", "args": terms}
            break
    else:
        raise SystemExit("no D(water_out) equation")
    a["equations"] = eqs
    V["water_out"]["description"] = V["water_out"]["description"].replace(
        "carried by section moving and coagulation", "carried by section moving and coagulation, and increased by "
        "nucleation (dwater_nuc),") if "dwater_nuc" not in V["water_out"]["description"] else V["water_out"]["description"]
    cs = [c for c in d["coupling"] if not (c.get("type") == "variable_map" and c.get("to") == "Aerosol.rh_nuc")]
    cs.append({"type": "variable_map", "from": "Host.relhum", "to": "Aerosol.rh_nuc", "transform": "param_to_var",
               "description": "case only: the relative humidity of nucleation's water (relhumclm)"})
    d["coupling"] = cs


p = C / "eqatmchem_scm_aerosol.esm"
d = json.load(open(p))
aerosol(d)
json.dump(d, open(p, "w"), indent=1)
print("ok", p)
