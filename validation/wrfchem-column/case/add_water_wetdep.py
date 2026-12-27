"""Case-only, WRF-Chem-rule cases only: rain scavenging of the stored aerosol water and the stored hysteresis water.

usage: add_water_wetdep.py <case>   (idempotent; after add_water_mixing.py, whose species-axis columns it uses)

wetdep_ls scavenges every chem species past the gases, so each section's water_a0b and hysw_a0b lose the same fraction
as its components. The next step's MOSAIC reads the hysteresis water, and its dry deposition the water.
"""
import json
import sys
from pathlib import Path

p = Path(sys.argv[1]) / "couplings/eqatmchem_scm_aerosol.esm"
d = json.loads(p.read_text())
a = d["models"]["Aerosol"]
V, eqs = a["variables"], {e["lhs"]: e for e in a["equations"] if isinstance(e["lhs"], str)}
assert "dhysw_mix" in V, "needs add_water_mixing.py"
if "dhysw_wet" in V:
    print("already applied", p)
    sys.exit()
NB, NC = (d["metaparameters"][n]["default"] for n in ("NBIN", "NCOMP"))
scale = eqs["chem_per_mole_fraction"]["rhs"]
assert len(scale["regions"]) == NC + 1
for j, (state, mix) in enumerate((("water_out", "dwater_mix"), ("hysw_out", "dhysw_mix"))):
    first = (NC + 1 + j) * NB
    scale["regions"].append([[first + 1, first + NB]])
    scale["values"].append({"op": "faq", "output_idx": ["b"], "args": [], "ranges": {"b": {"from": "bin"}}, "expr": {
        "op": "/", "args": [{"op": "*", "args": ["hp.factaernum", "hp.ug_per_g", "hp.mw_water_aer"]}, "one_ug_per_kg"]}})
    name = mix.replace("mix", "wet")
    q = {"op": "+", "args": [first, "b"]}
    V[name] = {"type": "unknown", "units": "1/s", "shape": ["lev", "bin"],
               "description": f"CASE ONLY: rain scavenging of {state} (wetdep_ls): ParticleWetDep.dc_dt unpacked."}
    a["equations"].append({"lhs": name, "rhs": {
        "op": "faq", "output_idx": ["k", "b"], "args": [], "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}},
        "expr": {"op": "/", "args": [{"op": "index", "args": ["dc_wet", "k", q]},
                                     {"op": "index", "args": ["chem_per_mole_fraction", q]}]}}})
    e, = (e for e in a["equations"] if isinstance(e["lhs"], dict) and e["lhs"]["args"][0] == state)
    e["rhs"]["args"].append(name)
p.write_text(json.dumps(d, indent=1))
print("ok", p)
