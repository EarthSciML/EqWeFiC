#!/usr/bin/env python3
"""Case-only diagnostic: snapshots of the aerosol state at stages of the chemistry step (2026-12-10).

  add_stage_snapshots.py <case dir> <in run config> <out run config>

Adds zero-tendency states Aerosol.snap_<stage>_r [lev, bin, comp] and snap_<stage>_n [lev, bin], and map nodes that copy
Aerosol.r and n into them right after a stage, so one run gives the state after each stage (msrun.py saves them as
snap_<stage>_r / _n in end_<K>.npz). They change no other state. Stages and the WRF-Chem dump each is compared with
(stage_compare.py):
  mix     after particle mixing      the aerosol of the mosaic dump's chem_in (after vertmx and CBM-Z)
  astem   after the ASTEM call       ms_rsub_bef (ASTEM's end, before move_sections)
  secmove after section moving       rsub_therm (= ms_rsub_aft)
"""
import json
import sys
from pathlib import Path

STAGES = [("mix", "after", {"leaf": "particle_mix"}), ("astem", "after", {"id": "astem_call"}),
          ("secmove", "after", {"id": "section_moving"})]

case, rc_in, rc_out = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
cd = case / "couplings"
pa = cd / "eqatmchem_scm_aerosol.esm"
d = json.load(open(pa))
a = d["models"]["Aerosol"]
for s, _, _ in STAGES:
    for q, shape, units in (("r", ["lev", "bin", "comp"], "mol/mol"), ("n", ["lev", "bin"], "1/mol")):
        v = f"snap_{s}_{q}"
        if v in a["variables"]:
            continue
        a["variables"][v] = {"type": "unknown", "units": units, "shape": shape, "default": 0.0,
                             "description": f"DIAGNOSTIC (case only): Aerosol.{q} right after the stage '{s}', "
                             "copied by a map; zero tendency."}
        a["equations"].append({"lhs": {"op": "D", "args": [v], "wrt": "t"}, "rhs": 0.0})
for q, idx, shape, units in (("r", ["k", "b", "c"], ["lev", "bin", "comp"], "mol/mol"), ("n", ["k", "b"], ["lev", "bin"], "1/mol")):
    v = f"snap_src_{q}"
    if v not in a["variables"]:
        a["variables"][v] = {"type": "unknown", "units": units, "shape": shape,
                             "description": f"DIAGNOSTIC (case only): Aerosol.{q} itself, the snapshot maps' source"}
        rng = {"k": {"from": "lev"}, "b": {"from": "bin"}, "c": {"from": "comp"}}
        a["equations"].append({"lhs": v, "rhs": {"op": "faq", "output_idx": idx, "args": [],
                                                 "ranges": {i: rng[i] for i in idx},
                                                 "expr": {"op": "index", "args": [q] + idx}}})
pa.write_text(json.dumps(d, indent=2) + "\n")

rc = json.load(open(cd / rc_in))
seq = rc["schedule"]["sequence"]
for s, _, match in STAGES:
    rc["operators"][f"snap_{s}"] = {"map": {f"Aerosol.snap_{s}_r": "Aerosol.snap_src_r", f"Aerosol.snap_{s}_n": "Aerosol.snap_src_n"}}
    if any(n.get("id") == f"snap_{s}" for n in seq):
        continue
    i = next(k for k, n in enumerate(seq) if all(n.get(kk) == vv for kk, vv in match.items()))
    seq.insert(i + 1, {"id": f"snap_{s}", "map": f"snap_{s}"})
(cd / rc_out).write_text(json.dumps(rc, indent=1) + "\n")
print("wrote", cd / rc_out, [n.get("id", n.get("leaf")) for n in seq])
