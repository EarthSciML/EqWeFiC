#!/usr/bin/env python3
"""Case-only, WRF-Chem-rule cases only: vertical mixing of the stored aerosol water.

usage: add_water_mixing.py <case>   (idempotent; after add_water_transfer_diag.py)

WRF-Chem (chem_opt = 170, CASE DEFAULT of dry_dep_driver's mix_select) runs vertmx on every chem species nv = 2 ..
num_chem, so each section's water_a0b (waterptr_aer) is mixed with the same ekmfull, dryrho_1d, zzfull and zz as the
other particle quantities, and mosaic_drydep_driver hands vertmx the section's deposition velocity for it (ddvel(l1) =
vdep_aer for ll = -1, water), capped as the other particle quantities are. The result is written back for kts .. kte-1
only. ASTEM overwrites the mixed water at every level, so it reaches no end state (dry deposition reads it before
vertmx). The hysteresis water (hysw_a0b), which WRF-Chem mixes alike and the next exchange reads, is a state of the
model and is mixed there (Aerosol.dhysw_mix).

Here the case's stored water, Aerosol.water_out, was carried only by section moving and coagulation. Edits (case copy
only, couplings/eqatmchem_scm_aerosol.esm):
  NMIXEDP 96 -> 104: ParticleMix's species axis gains the stored water of the eight sections (columns 97-104), packed
      into Aerosol.mixing_ratio as the components are (x hp.factgas), each with its section's capped deposition velocity
      in Aerosol.vd_mixed;
  Aerosol.dwater_mix: those columns of dC_mix unpacked (zero in the top layer, as dr_mix), added to D(water_out).
The tolerance-mode configs keep a case without this edit: there the water is formed from the state.
dry_dep_driver's floor max(epsilc, chem) is not applied, as for the other particle quantities.
"""
import json
import sys
from pathlib import Path

C = Path(sys.argv[1]) / "couplings"
p = C / "eqatmchem_scm_aerosol.esm"
d = json.load(open(p))
a = d["models"]["Aerosol"]
V = a["variables"]
assert "water_out" in V, "needs add_water_transfer_diag.py"
if "dwater_mix" in V:
    print("already applied", p); sys.exit()
NB = d["metaparameters"]["NBIN"]["default"]
NC = d["metaparameters"]["NCOMP"]["default"]
n0 = NC * NB + 2 * NB
mp = d["metaparameters"]["NMIXEDP"]
assert mp["default"] == n0, mp
mp["default"] = n0 + NB
mp["description"] = (
    "Particle quantities vertmx mixes here: the NCOMP component mixing ratios, the number mixing ratio and the "
    "hysteresis water of each of the NBIN sections (96), then CASE ONLY the stored water (Aerosol.water_out) of each "
    "section (8), 104.")
ix = lambda *x: {"op": "index", "args": list(x)}
faq2 = lambda e: {"op": "faq", "output_idx": ["k", "b"], "args": [],
                  "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}}, "expr": e}
eqs = {e["lhs"]: e for e in a["equations"] if isinstance(e["lhs"], str)}
mr = eqs["mixing_ratio"]["rhs"]
assert len(mr["regions"]) == NC + 2
mr["regions"].append([[1, "NLEV"], [n0 + 1, n0 + NB]])
mr["values"].append(faq2({"op": "*", "args": [ix("water_out", "k", "b"), "hp.factgas"]}))
vd = eqs["vd_mixed"]["rhs"]
assert len(vd["regions"]) == NC + 2
vd["regions"].append([[n0 + 1, n0 + NB]])
vd["values"].append(json.loads(json.dumps(vd["values"][0])))
V["dwater_mix"] = {"type": "unknown", "units": "1/s", "shape": ["lev", "bin"],
                   "description": "CASE ONLY: vertical mixing of the stored water (vertmx on water_a0b with the section's "
                                  "deposition velocity): ParticleMix.dC_dt unpacked, zero in the top layer as dr_mix."}
a["equations"].append({"lhs": "dwater_mix", "rhs": faq2({"op": "ifelse", "args": [
    {"op": ">=", "args": ["k", "NLEV"]}, 0.0,
    {"op": "/", "args": [ix("dC_mix", "k", {"op": "+", "args": [n0, "b"]}), "hp.factgas"]}]})})
e, = (e for e in a["equations"] if isinstance(e["lhs"], dict) and e["lhs"]["args"][0] == "water_out")
assert e["rhs"]["op"] == "+", e
e["rhs"]["args"].append("dwater_mix")
note = (" ROUND 9 (2026-12-10, case only, WRF-Chem-rule): the stored water is mixed by vertmx with the other particle "
        "quantities (ParticleMix columns 97-104); case/add_water_mixing.py.")
d["metadata"]["description"] = d["metadata"].get("description", "") + note
json.dump(d, open(p, "w"), indent=1)
print("ok", p)
