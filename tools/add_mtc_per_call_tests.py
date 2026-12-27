"""Add the hand test of ASTEM's once-per-call mass-transfer diameter (2026-12-10).

  couplings/eqatmchem_scm_aerosol.esm  eqatmchem_scm_aerosol_step364_mtc_per_call

From the step-364 test (the state and forcing of WRF's capture), with mtc_per_call = 1 and the held diameter
dp_wet_call set on levels 1 and 2: on level 2 to that test's dp_wet, as a run's map writes it at an ASTEM call's
entry, and on level 1 to 1.05 times it, a value the state's own diameter cannot be mistaken for. Expected: dp_wet_mtc
is the held value on both; Rates.dp_bg, the diameter aerosolmtc's kg are formed from for every gas, carries the same
values. On level 3 dp_wet_call is left unset (0), and dp_wet_mtc is that 0: the selection does not fall back to dp_wet
(a run writes dp_wet_call before anything reads it). With mtc_per_call = 0 (every other test) nothing changes.

    python3 tools/add_mtc_per_call_tests.py
"""
import json
from pathlib import Path

NLEV, NBIN = 59, 8
F = 1.05


def A(var, coords, expected, rel=1e-12, abs_=0.0):
    return {"variable": var, "time": 0.0, "expected": expected, "tolerance": {"rel": rel, "abs": abs_},
            "coords": coords}


def main():
    p = Path("couplings/eqatmchem_scm_aerosol.esm")
    d = json.load(open(p))
    tests = d["models"]["Aerosol"]["tests"]
    tid = "eqatmchem_scm_aerosol_step364_mtc_per_call"
    at = next((n for n, t in enumerate(tests) if t["id"] == tid), len(tests))
    base = next(t for t in tests if t["id"] == "eqatmchem_scm_aerosol_step364")
    dp = {}
    for a in base["assertions"]:
        if a["variable"] == "Aerosol.dp_wet" and a["coords"]["lev"] in (1, 2):
            dp[(a["coords"]["lev"], a["coords"]["bin"])] = a["expected"]
    assert len(dp) == 2 * NBIN, len(dp)
    po = json.loads(json.dumps(base["parameter_overrides"]))
    ic = json.loads(json.dumps(base["initial_conditions"]))
    po["Aerosol.mtc_per_call"] = 1.0
    call = [[0.0] * NBIN for _ in range(NLEV)]
    for b in range(NBIN):
        call[0][b] = F * dp[(1, b + 1)]
        call[1][b] = dp[(2, b + 1)]
    ic["Aerosol.dp_wet_call"] = call
    asserts = []
    for b in range(1, NBIN + 1):
        held = F * dp[(1, b)]
        asserts.append(A("Aerosol.dp_wet_mtc", {"lev": 1, "bin": b}, held))
        asserts.append(A("Rates.dp_bg", {"lev": 1, "bin": b, "gas": 4}, held))
        asserts.append(A("Aerosol.dp_wet_mtc", {"lev": 2, "bin": b}, dp[(2, b)]))
        asserts.append(A("Rates.dp_bg", {"lev": 2, "bin": b, "gas": 2}, dp[(2, b)]))
    asserts.append(A("Aerosol.dp_wet_mtc", {"lev": 3, "bin": 1}, 0.0))
    tests[at:at + 1] = [{
        "id": tid,
        "description": (
            "ASTEM's mass-transfer diameter once per ASTEM call (tools/add_mtc_per_call_tests.py): the step-364 "
            "test state with mtc_per_call = 1 and dp_wet_call set on level 2 to the step-364 test's dp_wet, as a run's "
            "map writes it at the call's entry (where WRF-Chem's ASTEM calls aerosolmtc once), and on level 1 to 1.05 "
            "times it. dp_wet_mtc and Rates.dp_bg (what Mtc.kg is formed from) are the held value on both. On level 3 "
            "dp_wet_call is unset (0) and so is dp_wet_mtc: there is no fallback to dp_wet."),
        "time_span": base["time_span"], "parameter_overrides": po, "initial_conditions": ic, "assertions": asserts}]
    p.write_text(json.dumps(d, indent=2, ensure_ascii=False) + "\n")
    print(tid, len(asserts))


if __name__ == "__main__":
    main()
