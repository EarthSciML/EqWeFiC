#!/usr/bin/env python3
"""Case-only diagnostic state Aerosol.water_out, the aerosol water a multi-step run carries (idempotent).

usage: add_water_out_diag.py <case>

Adds to the case's couplings/eqatmchem_scm_aerosol.esm a state with no tendency,
    Aerosol.water_out  (lev, bin; mol/mol), D(water_out) = 0,
which the run configs' map `water_diag` writes (the seed run config: at the end of the step; after
add_kelvin_pass_nodes.py --mode wrf: right after the tiny-absorption seed in every ASTEM sub-step). The run's output
then carries the aerosol water, which the multi-step driver (multistep/msrun.py) compares with WRF-Chem's and, with
MSRUN_CARRY_WATER=1, carries from step to step. It changes no other state.

The later case-only scripts build on it: add_water_phase_diag.py, add_water_transfer_diag.py (which replaces the zero
tendency by section moving's and coagulation's transfer of the water), add_water_update_diag.py,
add_drydep_stored_water.py, add_hysw_carry_diag.py.

The multi-step cases of 2026-12-05 (ms364, ms365) got this variable by hand; this script writes the same definition.
A case that already has Aerosol.water_out is left as it is (its tendency may already be add_water_transfer_diag.py's).
"""
import json
import sys
from pathlib import Path

p = Path(sys.argv[1]) / "couplings/eqatmchem_scm_aerosol.esm"
d = json.loads(p.read_text())
a = d["models"]["Aerosol"]
if "water_out" in a["variables"]:
    print("already has Aerosol.water_out:", p)
    sys.exit()
a["variables"]["water_out"] = {
    "type": "unknown", "units": "mol/mol", "shape": ["lev", "bin"], "default": 0.0,
    "description": "DIAGNOSTIC (multi-step comparison case only): the aerosol water water_rsub written here by a map "
                   "at the end of the step; no tendency."}
a["equations"].append({"lhs": {"op": "D", "args": ["water_out"], "wrt": "t"}, "rhs": 0.0})
p.write_text(json.dumps(d, indent=1))
print("ok", p)
