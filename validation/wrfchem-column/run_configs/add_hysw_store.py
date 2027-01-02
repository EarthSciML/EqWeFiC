#!/usr/bin/env python3
"""The hysteresis water stored at the end of the gas-particle exchange, in both modes (idempotent).

usage: add_hysw_store.py <in run.json> <out run.json>

Adds the map hysw_store (Aerosol.hysw := Aerosol.hysw_end) right after the exchange and before section moving: after the
ASTEM call (astem_call) of the WRF-Chem-rule mode, after the sub-steps and the stored water (astem_substeps, water_out)
of the tolerance mode. WRF-Chem stores rsub(hyswptr_aer) there, at the end of mosaic_dynamic_solver. What is stored, and
how the particles carry it until the next exchange, is the model's (couplings/eqatmchem_scm_aerosol.esm, THE HYSTERESIS
WATER): the run config only says when.
"""
import json
import sys

src, dst = sys.argv[1:3]
d = json.load(open(src))
d["operators"]["hysw_store"] = {"map": {"Aerosol.hysw": "Aerosol.hysw_end"}}
top = d["schedule"]["sequence"]
top[:] = [n for n in top if n.get("id") != "hysw_store"]
ids = [n.get("id") for n in top]
if "astem_call" in ids:
    i = ids.index("astem_call")
elif "astem_substeps" in ids:
    i = ids.index("astem_substeps")
    if ids[i + 1] == "water_out":
        i += 1
else:
    raise SystemExit(f"{src}: no gas-particle exchange (astem_call or astem_substeps)")
top.insert(i + 1, {"id": "hysw_store", "map": "hysw_store"})
note = (" add_hysw_store.py: the hysteresis water stored at the end of the gas-particle exchange (Aerosol.hysw_end), then "
        "carried with the particles.")
if note not in d.get("description", ""):
    d["description"] = d.get("description", "") + note
json.dump(d, open(dst, "w"), indent=1, ensure_ascii=False)
print("ok", dst)
