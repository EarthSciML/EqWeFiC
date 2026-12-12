#!/usr/bin/env python3
"""Bring EqWeFiC's host-gas entry clip in section moving (branch secmove-gas-clip, stacked on section-moving-remap)
into a case (idempotent). WRF-Chem-rule only in effect: the clip is nonzero only with SecMoveStep.dt_step > 0, which
the WRF-rule run config binds to the section-moving node (apply_secmove_finite.py); tolerance configs leave it 0.

usage: apply_secmove_gasclip.py <case> <eqwefic worktree>

Model files (the EqWeFiC PR, copied or applied as that PR applies them, since the case's coupling documents carry
case-only edits):
  components/aerosol/mosaic/section_moving.esm   copied from the worktree (gas[lev, gsp], dgas_dt = (max(0, gas) -
                                                 gas)/dt_step when dt_step > 0)
  couplings/cbmz_column.esm          CBMZColumn.movesect_<G> (default 0) added to D(<G>) for the sixteen host gases
  couplings/eqatmchem_scm_aerosol.esm  Host.gas -> SecMoveStep.gas; SecMoveStep.dgas_dt -> Aerosol.dgas_ms;
                                     Aerosol.movesect_<g> = dgas_ms[:, i] hp.factgas cbmz_conv -> CBMZColumn.movesect_<G>
The run config needs no change: the secmove operator selects SecMoveStep and Host, which own the new terms.
"""
import json
import shutil
import sys
from pathlib import Path

case, wt = Path(sys.argv[1]), Path(sys.argv[2])
shutil.copy(wt / "components/aerosol/mosaic/section_moving.esm", case / "components/aerosol/mosaic/section_moving.esm")
C = case / "couplings"
w = json.load(open(wt / "couplings/cbmz_column.esm"))["models"]["CBMZColumn"]
p = C / "cbmz_column.esm"
d = json.load(open(p))
m = d["models"]["CBMZColumn"]
G = [k[len("movesect_"):] for k in w["variables"] if k.startswith("movesect_")]
assert len(G) == 16, G
if "movesect_NH3" not in m["variables"]:
    for g in G:
        m["variables"][f"movesect_{g}"] = w["variables"][f"movesect_{g}"]
    n = 0
    for e in m["equations"]:
        l = e["lhs"]
        if isinstance(l, dict) and l.get("op") == "D" and l["args"][0] in G:
            t = f"movesect_{l['args'][0]}"
            if isinstance(e["rhs"], dict) and e["rhs"].get("op") == "+":
                e["rhs"]["args"].append(t)
            else:
                e["rhs"] = {"op": "+", "args": [e["rhs"], t]}
            n += 1
    assert n == 16, n
    json.dump(d, open(p, "w"), indent=1)
wta = json.load(open(wt / "couplings/eqatmchem_scm_aerosol.esm"))
wA = wta["models"]["Aerosol"]
p = C / "eqatmchem_scm_aerosol.esm"
d = json.load(open(p))
A = d["models"]["Aerosol"]
if "dgas_ms" not in A["variables"]:
    names = ["dgas_ms"] + [f"movesect_{g.lower()}" for g in G]
    for v in names:
        A["variables"][v] = wA["variables"][v]
    A["equations"] += [e for e in wA["equations"] if e.get("lhs") in names]
    want = [c for c in wta["coupling"] if c.get("type") == "variable_map" and
            (c["to"] in ("SecMoveStep.gas", "Aerosol.dgas_ms") or c["to"].startswith("CBMZColumn.movesect_"))]
    assert len(want) == 18, len(want)
    d["coupling"] += want
    d["metadata"]["description"] += (" ROUND 9 (2026-12-10): section moving clips the sixteen host gases at 0 on entry "
                                     "as move_sections_initial_conform does (EqWeFiC secmove-gas-clip; "
                                     "scripts/apply_secmove_gasclip.py).")
    json.dump(d, open(p, "w"), indent=1)
print("ok", case)
