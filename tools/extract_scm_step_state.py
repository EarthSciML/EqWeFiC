#!/usr/bin/env python3
"""Write the EqWeather-SCM state entering one WRF step as a JSON sidecar.

The integrator plans a document, not an inline test, so a run from a given WRF
step needs that step's initial state and its step-dependent scalars as data.
This script reads them -- numbers only, CLAUDE.md's allowed use -- and writes
``couplings/tests/eqweather_scm_step<N>_state.json``:

    {"step": N, "sources": {...},
     "initial_conditions": {u, v, w, phi_p, theta_m, qv, qc, qr, qi, qs, qg, T_s, T_sk},
     "parameter_overrides": {psfc0, *_prev0, xtime0, julian0}}

with the keys and meanings of the inline test ``eqweather_scm_traj_step1410_60s``
of ``couplings/eqweather_scm_trajectory.esm``, whose other overrides (the
surface properties, the sounding constants, the sun's site) do not change with
the step and are taken from that test by whoever uses the sidecar.

Sources (em_scm_xy reference run, real32 WRF):
- the state: ``data/eqwefic/scm_ref_perstep`` wrfout frame N - 1 (the state
  entering step N; frame 1409 enters step 1410, see the trajectory test);
- psfc0, xtime0, julian0 and the previous-step surface-layer inputs (ust, mol,
  qsfc, hfx, qfx, pblh, znt): the subassembly dumps of step N
  (``subassembly_all_N`` for psfc, ``subassembly_pbl_N`` for the rest);
- ustm, chs, chs2, cqs2: the sfclayrev kernel dump of that step's call
  (``sfclayrev/scm_ref_<2N>``, or ``scm_ref_1`` for step 1).

At step 1 WRF's surface layer starts cold: ust 1e-4, mol, qsfc, hfx, qfx and
pblh 0, ustm 0, and cqs2 is uninitialized memory in the kernel dump (4.7e30);
it is written as 0.0 and flagged in "notes".

Usage:
    python3 tools/extract_scm_step_state.py --step 1
    python3 tools/extract_scm_step_state.py --verify   # step 1410 against the trajectory test
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import xarray as xr

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "tools"))
import esm_dump  # noqa: E402

DATA = "/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/"
PERSTEP = DATA + "scm_ref_perstep/wrfout_d01_1999-10-22_19:00:00"
DUMPS = DATA + "dumps/"
WRF = {"u": "U", "v": "V", "w": "W", "phi_p": "PH", "theta_m": "THM", "qv": "QVAPOR",
       "qc": "QCLOUD", "qr": "QRAIN", "qi": "QICE", "qs": "QSNOW", "qg": "QGRAUP"}
PBL = {"pblh_prev0": "pblh", "znt_prev0": "znt", "ust_prev0": "ust", "mol_prev0": "mol",
       "qsfc_prev0": "qsfc", "hfx_prev0": "hfx", "qfx_prev0": "qfx"}
SFC = {"ustm_prev0": "ustm", "chs_prev0": "chs", "chs2_prev0": "chs2", "cqs2_prev0": "cqs2"}


def column(ds, name, frame):
    return np.asarray(ds[name].values[frame], dtype=np.float64)[..., 1, 1]


def scalar(v):
    return float(np.ravel(v)[0])


def extract(step: int) -> dict:
    ds = xr.open_dataset(PERSTEP)
    frame = step - 1
    ic = {}
    for k, w in WRF.items():
        x = column(ds, w, frame)
        if k == "theta_m":
            x = x + 300.0
        ic[k] = [float(a) for a in x]
    tslb = column(ds, "TSLB", frame)
    ic["T_s"] = [float(a) for a in tslb[:4]]
    ic["T_sk"] = float(column(ds, "TSK", frame))
    allv = esm_dump.load(f"{DUMPS}subassembly/esm_dump_subassembly_all_{step}.json")["vars"]
    pbl = esm_dump.load(f"{DUMPS}subassembly/esm_dump_subassembly_pbl_{step}.json")["vars"]
    sfc_call = 1 if step == 1 else 2 * step
    sfc = esm_dump.load(f"{DUMPS}sfclayrev/scm_ref_{sfc_call}.json")["vars"]
    po = {"psfc0": scalar(allv["psfc"])}
    for k, n in PBL.items():
        po[k] = scalar(pbl[n])
    notes = []
    for k, n in SFC.items():
        x = scalar(sfc[n])
        if np.isfinite(x) and abs(x) > 1e20:
            notes.append(f"{k}: the kernel dump holds {x:.4g} (uninitialized at a cold start); written as 0.0")
            x = 0.0
        po[k] = x
    po["xtime0"] = scalar(pbl["xtime"])
    po["julian0"] = scalar(pbl["julian"])
    for group, values in (("initial_conditions", ic), ("parameter_overrides", po)):
        for name, value in values.items():
            if not np.isfinite(value).all():
                raise ValueError(f"Step {step} {group}.{name} contains a nonfinite value")
    return {
        "step": step,
        "sources": {
            "state": f"{PERSTEP} frame {frame}",
            "scalars": [f"subassembly_all_{step}", f"subassembly_pbl_{step}", f"sfclayrev/scm_ref_{sfc_call}"],
        },
        "notes": notes,
        "initial_conditions": ic,
        "parameter_overrides": po,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", type=int)
    ap.add_argument("--verify", action="store_true")
    a = ap.parse_args()
    if a.verify:
        got = extract(1410)
        doc = json.load(open(os.path.join(REPO, "couplings/eqweather_scm_trajectory.esm")))
        test = doc["models"]["EqWeatherScm"]["tests"][0]
        bad = 0
        for k, want in test["initial_conditions"].items():
            if not np.array_equal(got["initial_conditions"][k], want):
                print(f"initial_conditions.{k}: differs")
                bad += 1
        for k, g in got["parameter_overrides"].items():
            w = test["parameter_overrides"].get(k, doc["models"]["EqWeatherScm"]["variables"].get(k, {}).get("default"))
            if w is None or g != w:
                print(f"parameter_overrides.{k}: {g} vs {w}"); bad += 1
        print("verify: OK" if bad == 0 else f"verify: {bad} differences")
        sys.exit(1 if bad else 0)
    out = extract(a.step)
    path = os.path.join(REPO, f"couplings/tests/eqweather_scm_step{a.step}_state.json")
    serialized = json.dumps(out, indent=1, allow_nan=False)
    with open(path, "w") as f:
        f.write(serialized + "\n")
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
