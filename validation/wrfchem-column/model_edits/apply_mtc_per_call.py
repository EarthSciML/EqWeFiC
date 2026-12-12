#!/usr/bin/env python3
"""ASTEM's mass-transfer coefficients once per ASTEM call, as WRF-Chem (2026-12-10): patch a couplings directory.

  apply_mtc_per_call.py <couplings dir>

Edits (idempotent; the same edits as EqWeFiC branch wrfrule-mtc-per-call), eqatmchem_scm_aerosol.esm, model Aerosol:
  - dp_wet_call [lev, bin] (zero tendency): the wet diameter at the ASTEM call's entry, set by a run's map
    (Aerosol.dp_wet_call <- Aerosol.dp_wet right after the entry MESA solve).
  - mtc_per_call (switch, default 0) and dp_wet_mtc = dp_wet_call where mtc_per_call = 1 and dp_wet_call > 0, else
    dp_wet. GasParticle.dp_wet (the diameter aerosolmtc's kg are formed from, for the non-volatile stage and every
    semi-volatile sub-step) reads dp_wet_mtc instead of dp_wet.
WRF-Chem's ASTEM (module_mosaic_astem.F) calls aerosolmtc once, after the opening aerosol_phase_state /
calc_dry_n_wet_aerosol_props pass and before ASTEM_non_volatiles, and keeps those kg for every sub-step; with the
default 0 the kg follow the state (the converged, tolerance-mode form).
"""
import json
import sys
from pathlib import Path

DESC_DP = ("The wet diameter of the state, calc_dry_n_wet_aerosol_props: (1.90985 (vol_dry + 1.e-3 water)/num)^0.3333333, "
           "vol_dry and water from the phase state at the state and the solved water activity. ASTEM's "
           "mass-transfer coefficients are formed from dp_wet_mtc: this diameter, or, with mtc_per_call = 1, the "
           "one at the ASTEM call's entry (WRF-Chem calls aerosolmtc once per ASTEM call, after the opening "
           "phase-state pass).")


def ix(v):
    return {"op": "index", "args": [v, "k", "b"]}


def patch(d):
    a = d["models"]["Aerosol"]
    V = a["variables"]
    if "dp_wet_mtc" in V:
        return False
    V["dp_wet"]["description"] = DESC_DP
    V["dp_wet_call"] = {
        "type": "unknown", "units": "cm", "shape": ["lev", "bin"], "default": 0.0,
        "description": "The wet diameter at the ASTEM call's entry: zero tendency, set by a WRF-Chem-rule run's map "
                       "(Aerosol.dp_wet_call <- Aerosol.dp_wet right after the entry phase-state / MESA pass, where "
                       "WRF-Chem's ASTEM calls aerosolmtc). Read through dp_wet_mtc when mtc_per_call = 1."}
    V["mtc_per_call"] = {
        "type": "parameter", "units": "1", "default": 0.0,
        "description": "1: ASTEM's mass-transfer coefficients from the wet diameter at the ASTEM call's entry "
                       "(dp_wet_call), as WRF-Chem's ASTEM calls aerosolmtc once per call and keeps kg over the "
                       "non-volatile stage and every semi-volatile sub-step (a WRF-Chem-rule run's setting); 0 (the "
                       "default): kg follow the state's wet diameter."}
    V["dp_wet_mtc"] = {
        "type": "unknown", "units": "cm", "shape": ["lev", "bin"],
        "description": "The wet diameter ASTEM forms its mass-transfer coefficients with (GasParticle.dp_wet): "
                       "dp_wet_call where mtc_per_call = 1 and dp_wet_call has been set (> 0), else dp_wet."}
    a["equations"].append({"lhs": "dp_wet_mtc", "rhs": {
        "op": "faq", "output_idx": ["k", "b"], "args": [], "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}},
        "expr": {"op": "ifelse", "args": [
            {"op": "*", "args": [{"op": ">", "args": ["mtc_per_call", 0.5]},
                                 {"op": ">", "args": [ix("dp_wet_call"), 0.0]}]},
            ix("dp_wet_call"), ix("dp_wet")]}}})
    a["equations"].append({"lhs": {"op": "D", "args": ["dp_wet_call"], "wrt": "t"}, "rhs": 0.0})
    n = 0
    for c in d["coupling"]:
        if c.get("type") == "variable_map" and c["from"] == "Aerosol.dp_wet" and c["to"] == "GasParticle.dp_wet":
            c["from"] = "Aerosol.dp_wet_mtc"
            c["description"] = ("the wet diameter ASTEM's mass-transfer coefficients are formed from (the state's, "
                                "or the ASTEM call's entry value with mtc_per_call = 1)")
            n += 1
    assert n == 1, n
    return True


def main(argv=None):
    argv = argv or sys.argv
    pa = Path(argv[1]) / "eqatmchem_scm_aerosol.esm"
    d = json.load(open(pa))
    if patch(d):
        pa.write_text(json.dumps(d, indent=2, ensure_ascii=False) + "\n")
        print("patched", pa)


if __name__ == "__main__":
    main()
