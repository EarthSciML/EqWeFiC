#!/usr/bin/env python3
"""Case-only (multi-step comparison case, like Aerosol.water_out): the stored aerosol water is carried by section
moving and coagulation, as WRF-Chem carries it.

usage: add_water_transfer_diag.py <case>   (idempotent)

WRF-Chem keeps the aerosol water as a quantity of rsub (waterptr_aer). After ASTEM, section moving (move_sections)
moves it between sections with the particle volume, and coagulation (mosaic_coag_1clm, coagsolv's twelfth composition
column) moves it with the coagulating particles; both read and change that stored water. The dumps of steps 364-413
(rsub_therm, ms_rsub_bef/aft, rsub_newnuc, rsub_coag) show section moving moving 1.7e-3 of the column's water between
sections each step (median; net 1e-9) and coagulation 1.1e-4 (net 1e-9). Coagulation is also where the ~2e-14 of
water in levels 54-58, section 2 comes from: ASTEM leaves those sections all solid with no water (rsub_therm 0) and
coagulation brings water in from the wet section 1. The comparison's water diagnostic Aerosol.water_out held the water
after ASTEM's last phase update, with neither transfer.

Edits (case copies only):
  mosaic_aerchemistry_column.esm  Column.water_carried (parameter): the stored water coagulation and section moving
                                  carry
  lib/mosaic_aerchemistry_processes.esm  coagulation's entry reads Column.water_carried (was Column.water)
  lib/chem170_join.esm            section moving's water reads AerChem.water_carried (was AerChem.water)
  eqatmchem_scm_aerosol.esm       Aerosol.water_out -> AerChem.water_carried; Aerosol.dq_coag_all <- AerChem.dq_coag;
                                  D(water_out) = dwater_ms + dwater_coag (section moving's and coagulation's
                                  transfer of the twelfth quantity)
Dry deposition still reads Column.water (the phase state's water): the stored water starts each step at 0 here.
"""
import json
import sys
from pathlib import Path

C = Path(sys.argv[1]) / "couplings"


def rw(p, f):
    d = json.load(open(p))
    f(d)
    json.dump(d, open(p, "w"), indent=1)


def aerchem(d):
    m = d["models"]["Column"]
    m["variables"]["water_carried"] = {
        "type": "parameter", "units": "mol/mol", "shape": ["lev", "bin"], "default": 0.0,
        "description": "CASE ONLY: the stored aerosol water that coagulation and section moving carry (WRF-Chem's rsub "
                       "water after ASTEM), coupled from Aerosol.water_out."}


def relink(src_old, src_new, to):
    def f(d):
        n = 0
        for c in d["coupling"]:
            if c.get("type") == "variable_map" and c.get("to") == to and c.get("from") in (src_old, src_new):
                c["from"] = src_new
                n += 1
        assert n == 1, (to, n)
    return f


def aerosol(d):
    a = d["models"]["Aerosol"]
    V = a["variables"]
    V["dq_coag_all"] = {"type": "parameter", "units": "1/s", "shape": ["lev", "bin", "cq"], "default": 0.0,
                        "description": "CASE ONLY coupling target: AerChem.dq_coag, coagulation's tendencies of its "
                                       "composition columns (the ten components, the hysteresis water, the water)."}
    ix = lambda *x: {"op": "index", "args": list(x)}
    faq = lambda e: {"op": "faq", "output_idx": ["k", "b"], "args": [],
                     "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}}, "expr": e}
    V["dwater_ms"] = {"type": "unknown", "units": "1/s", "shape": ["lev", "bin"],
                      "description": "CASE ONLY: section moving's transfer of the stored water (dq_ms, its twelfth quantity)."}
    V["dwater_coag"] = {"type": "unknown", "units": "1/s", "shape": ["lev", "bin"],
                        "description": "CASE ONLY: coagulation's transfer of the stored water (dq_coag_all, its twelfth column)."}
    V["water_out"]["description"] = (
        "DIAGNOSTIC (multi-step comparison case only): the stored aerosol water, written by maps in the ASTEM "
        "sub-steps and then carried by section moving and coagulation (D(water_out) = dwater_ms + dwater_coag), "
        "as WRF-Chem carries its rsub water.")
    keep = [e for e in a["equations"] if not (
        e.get("lhs") in ("dwater_ms", "dwater_coag") or
        (isinstance(e.get("lhs"), dict) and e["lhs"].get("op") == "D" and e["lhs"]["args"] == ["water_out"]))]
    keep += [
        {"lhs": "dwater_ms", "rhs": faq(ix("dq_ms", "k", "b", 12))},
        {"lhs": "dwater_coag", "rhs": faq(ix("dq_coag_all", "k", "b", 12))},
        {"lhs": {"op": "D", "args": ["water_out"], "wrt": "t"}, "rhs": {"op": "+", "args": ["dwater_ms", "dwater_coag"]}},
    ]
    a["equations"] = keep
    cs = [c for c in d["coupling"] if not (c.get("type") == "variable_map" and
                                           c.get("to") in ("AerChem.water_carried", "Aerosol.dq_coag_all"))]
    cs += [{"type": "variable_map", "from": "Aerosol.water_out", "to": "AerChem.water_carried", "transform": "param_to_var",
            "description": "case only: the stored water coagulation and section moving carry"},
           {"type": "variable_map", "from": "AerChem.dq_coag", "to": "Aerosol.dq_coag_all", "transform": "param_to_var",
            "description": "case only: coagulation's composition tendencies, for the stored water"}]
    d["coupling"] = cs


rw(C / "mosaic_aerchemistry_column.esm", aerchem)
rw(C / "lib/mosaic_aerchemistry_processes.esm", relink("Column.water", "Column.water_carried", "CoagEntry.water_in"))
rw(C / "lib/chem170_join.esm", relink("AerChem.water", "AerChem.water_carried", "Join.water_aer"))
rw(C / "eqatmchem_scm_aerosol.esm", aerosol)
print("ok", C)
