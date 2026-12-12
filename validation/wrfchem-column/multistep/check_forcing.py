#!/usr/bin/env python3
"""Check stepdata.step_forcing against the defaults of a planned case (2026-12-05 check of the multi-step mapping).

usage: check_forcing.py <plan dir> [K] [--run-dir]

step_forcing(K) of the data directory's own captures (dumps/chem170_full_mosaic and chem170_full/run_met's history,
which a case built by make_aerosol_case.py from the step-K test takes its defaults from), or with --run-dir of the
WRF-Chem run of jobs/wrf_span.sh, compared with every parameter default of <plan dir>/derived/*.esm: prints the
parameters it does not find, a shape mismatch, or the largest relative difference where it is not zero.
Aerosol.hysw differs in a case made by msrun.py: step_forcing gives MOSAIC's entry value (rsub_in), and the driver
then overwrites it with the start state's (WRF-Chem's chem_in), which is the one a run uses.
"""
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]
import stepdata as sd  # noqa: E402
import wrfchem_paths as P  # noqa: E402

plan = sys.argv[1]
K = int(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else 364
if "--run-dir" in sys.argv:
    po = sd.step_forcing(K)
else:
    D = P.data()
    po = sd.step_forcing(K, dumps=f"{D}/dumps/chem170_full_mosaic",
                         wrfout=f"{D}/chem170_full/run_met/wrfout_d01_1997-06-20_12:00:00")
defs = {}
for f in glob.glob(f"{plan}/derived/*.esm"):
    d = json.load(open(f))
    for mn, m in d["models"].items():
        for vn, v in m["variables"].items():
            if v.get("type") == "parameter" and "default" in v:
                defs[f"{mn}.{vn}"] = v["default"]
for k, v in po.items():
    if k not in defs:
        print("MISSING", k)
        continue
    a = np.asarray(v, float).ravel()
    b = np.asarray(defs[k], float).ravel()
    if a.shape != b.shape:
        print("SHAPE", k, a.shape, b.shape)
        continue
    err = np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-300)) if a.size else 0
    if err > 0:
        print(k, "max rel diff", err)
print("checked", len(po))
