"""Test of Aerosol.water_rsub_zsr (couplings/eqatmchem_scm_aerosol.esm) against WRF-Chem's ASTEM entry water.

usage: python3 tools/fill_water_rsub_zsr_test.py [--rel-liquid R] [--rel-mixed R]   (from the repository root; idempotent)

Adds the test eqatmchem_scm_aerosol_step364_water_zsr: the state of eqatmchem_scm_aerosol_step364 (ASTEM's
capture at step 364), asserting Aerosol.water_rsub_zsr in every section against the water_a WRF-Chem's
ASTEM tape records at the step's ASTEM entry (data/eqwefic/chem170_full/mosaic/astem.tape.gz, BIN records
of tape step 363 = model step 364), divided by conv2a = cairclm 1e6 18 1e-3 (map_mosaic_species): 0 exactly in
the all-solid sections (jaerosolstate 1), within rel 1.2e-2 in the all-liquid sections and 5e-2 in the
mixed ones (the measured worst errors, 1.1e-2 and 4.5e-2; medians 5.5e-4 and 5.5e-5).
"""
import argparse
import copy
import gzip
import json
from pathlib import Path

import numpy as np

DATA = Path("/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic")
ap = argparse.ArgumentParser()
ap.add_argument("--rel-liquid", type=float, default=1.2e-2)
ap.add_argument("--rel-mixed", type=float, default=5e-2)
a = ap.parse_args()

P = Path("couplings/eqatmchem_scm_aerosol.esm")
doc = json.loads(P.read_text())
am = doc["models"]["Aerosol"]
base = next(t for t in am["tests"] if t["id"] == "eqatmchem_scm_aerosol_step364")
cair = np.asarray(json.loads((DATA / "dumps/chem170_full_mosaic/esm_dump_mosaic_364.json").read_text())
                  ["vars"]["cairclm"]["data"], dtype=float)
conv2a = cair * 1e6 * 18.0 * 1e-3   # cairclm is mol/cm3
state, water = {}, {}
with gzip.open(DATA / "chem170_full/mosaic/astem.tape.gz", "rt") as f:
    for line in f:
        q = line.split()
        if q[0] != "BIN" or int(q[1]) != 363:
            continue
        lev, b = int(q[2]), int(q[4])
        v = [float(x) for x in q[5:]]
        state[(lev, b)] = int(v[0])
        water[(lev, b)] = v[5]
assert len(state) == 59 * 8
asr = []
nsolid = 0
for (lev, b), st in sorted(state.items()):
    c = {"lev": lev, "bin": b}
    if st == 1:
        nsolid += 1
        asr.append({"variable": "Aerosol.water_rsub_zsr", "time": 0.0, "expected": 0.0,
                    "tolerance": {"rel": 0.0, "abs": 0.0}, "coords": c})
    else:
        asr.append({"variable": "Aerosol.water_rsub_zsr", "time": 0.0, "expected": water[(lev, b)] / conv2a[lev - 1],
                    "tolerance": {"rel": a.rel_liquid if st == 2 else a.rel_mixed, "abs": 0.0}, "coords": c})
t = copy.deepcopy({k: v for k, v in base.items() if k != "assertions"})
t["id"] = "eqatmchem_scm_aerosol_step364_water_zsr"
t["description"] = (
    "The step-364 test state (ASTEM's capture). Aerosol.water_rsub_zsr, the aerosol water as WRF-Chem stores it, "
    "against the water_a of WRF-Chem's ASTEM tape at the step's ASTEM entry (chem170_full/mosaic/astem.tape.gz, BIN "
    f"records of tape step 363) over conv2a = cairclm 1e6 18 1e-3: 0 exactly in the {nsolid} all-solid sections "
    "(jaerosolstate 1), within rel "
    f"{a.rel_liquid:g} in the all-liquid sections (measured: median 5.5e-4, worst 1.1e-2) and {a.rel_mixed:g} in the "
    "mixed ones (median 5.5e-5, worst 4.5e-2, levels 50-59, where the MESA solids the test holds differ) "
    "(tools/fill_water_rsub_zsr_test.py).")
t["assertions"] = asr
am["tests"] = [x for x in am["tests"] if x["id"] != t["id"]] + [t]
P.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
print(f"{len(asr)} assertions, {nsolid} all solid")
