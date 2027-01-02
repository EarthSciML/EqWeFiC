"""Case-only, WRF-Chem-rule cases only: rain scavenging of the stored aerosol water.

usage: add_water_wetdep.py <case>   (idempotent; after add_water_mixing.py, whose species-axis columns it uses)

wetdep_ls scavenges every chem species past the gases, so each section's water_a0b loses the same fraction as its
components. The next step's dry deposition reads it. The hysteresis water is a state of the model and is scavenged
there (Aerosol.dhysw_wet).
"""
import json
import sys
from pathlib import Path

p = Path(sys.argv[1]) / "couplings/eqatmchem_scm_aerosol.esm"
d = json.loads(p.read_text())
a = d["models"]["Aerosol"]
V, eqs = a["variables"], {e["lhs"]: e for e in a["equations"] if isinstance(e["lhs"], str)}
assert "dwater_mix" in V, "needs add_water_mixing.py"
if "dwater_wet" in V:
    print("already applied", p)
    sys.exit()
NB, NC = (d["metaparameters"][n]["default"] for n in ("NBIN", "NCOMP"))
scale = eqs["chem_per_mole_fraction"]["rhs"]
assert len(scale["regions"]) == NC + 2
first = (NC + 2) * NB
scale["regions"].append([[first + 1, first + NB]])
scale["values"].append({"op": "faq", "output_idx": ["b"], "args": [], "ranges": {"b": {"from": "bin"}}, "expr": {
    "op": "/", "args": [{"op": "*", "args": ["hp.factaernum", "hp.ug_per_g", "hp.mw_water_aer"]}, "one_ug_per_kg"]}})
q = {"op": "+", "args": [first, "b"]}
V["dwater_wet"] = {"type": "unknown", "units": "1/s", "shape": ["lev", "bin"],
                   "description": "CASE ONLY: rain scavenging of water_out (wetdep_ls): ParticleWetDep.dc_dt unpacked."}
a["equations"].append({"lhs": "dwater_wet", "rhs": {
    "op": "faq", "output_idx": ["k", "b"], "args": [], "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}},
    "expr": {"op": "/", "args": [{"op": "index", "args": ["dc_wet", "k", q]},
                                 {"op": "index", "args": ["chem_per_mole_fraction", q]}]}}})
e, = (e for e in a["equations"] if isinstance(e["lhs"], dict) and e["lhs"]["args"][0] == "water_out")
e["rhs"]["args"].append("dwater_wet")
p.write_text(json.dumps(d, indent=1))
print("ok", p)
