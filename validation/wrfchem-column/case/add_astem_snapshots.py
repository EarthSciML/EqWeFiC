#!/usr/bin/env python3
"""Case-only diagnostic: snapshots inside the ASTEM call (2026-12-10), after add_stage_snapshots.py.

  add_astem_snapshots.py <case dir> <in run config> <out run config>

Adds zero-tendency states Aerosol.snap_<stage>_<q> and map nodes that copy a quantity into them right after a node
of the ASTEM call, so one run gives, per step, what WRF-Chem's MOSAIC dump has at the same point (msrun.py saves
them in end_<K>.npz):

  entry   after mesa_entry (ASTEM's opening phase-state pass, where WRF-Chem calls aerosolmtc once per call):
          dp_wet (the dump's mtc_dpwet), kg of NH3 and HNO3 (mtc_kg), the gas NH3 and HNO3 ASTEM starts from,
          and r
  nonvol  after the non-volatile stage: r
  astem   after the ASTEM call: dp_wet and kg of NH3 and HNO3 (what the last sub-step used)
"""
import json
import sys
from pathlib import Path

Q = {  # name: (source, shape, units)
    "r": ("Aerosol.snap_src_r", ["lev", "bin", "comp"], "mol/mol"),
    "dpwet": ("Aerosol.dp_wet", ["lev", "bin"], "cm"),
    "kgnh3": ("Rates.kg_nh3", ["lev", "bin"], "1/s"),
    "kghno3": ("Rates.kg_hno3", ["lev", "bin"], "1/s"),
    "gasnh3": ("Rates.gas_nh3", ["lev"], "nmol/m^3"),
    "gashno3": ("Rates.gas_hno3", ["lev"], "nmol/m^3"),
}
STAGES = [("entry", "mesa_entry", ["r", "dpwet", "kgnh3", "kghno3", "gasnh3", "gashno3"]),
          ("nonvol", "nonvol", ["r"]),
          ("astem", "astem_call", ["dpwet", "kgnh3", "kghno3"])]

case, rc_in, rc_out = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
cd = case / "couplings"
pa = cd / "eqatmchem_scm_aerosol.esm"
d = json.load(open(pa))
a = d["models"]["Aerosol"]
assert "snap_src_r" in a["variables"], "run add_stage_snapshots.py first"
for s, _, qs in STAGES:
    for q in qs:
        v = f"snap_{s}_{q}"
        if v in a["variables"]:
            continue
        src, shape, units = Q[q]
        a["variables"][v] = {"type": "unknown", "units": units, "shape": shape, "default": 0.0,
                             "description": f"DIAGNOSTIC (case only): {src} right after the node '{s}', copied by a "
                             "map; zero tendency."}
        a["equations"].append({"lhs": {"op": "D", "args": [v], "wrt": "t"}, "rhs": 0.0})
pa.write_text(json.dumps(d, indent=2) + "\n")


def insert_after(seq, node_id, new):
    for i, n in enumerate(seq):
        if n.get("id") == node_id:
            seq.insert(i + 1, new)
            return True
        for key in ("sequence",):
            if key in n and insert_after(n[key], node_id, new):
                return True
        if "subcycle" in n and insert_after(n["subcycle"]["sequence"], node_id, new):
            return True
    return False


def has_id(seq, node_id):
    for n in seq:
        if n.get("id") == node_id:
            return True
        if "sequence" in n and has_id(n["sequence"], node_id):
            return True
        if "subcycle" in n and has_id(n["subcycle"]["sequence"], node_id):
            return True
    return False


rc = json.load(open(cd / rc_in))
seq = rc["schedule"]["sequence"]
for s, node, qs in STAGES:
    op = f"snapx_{s}"
    rc["operators"][op] = {"map": {f"Aerosol.snap_{s}_{q}": Q[q][0] for q in qs}}
    if not has_id(seq, op):
        assert insert_after(seq, node, {"id": op, "map": op}), node
(cd / rc_out).write_text(json.dumps(rc, indent=1) + "\n")
print("wrote", cd / rc_out)
