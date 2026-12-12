"""Add the hand test of ASTEM's once-per-call mass-transfer diameter (2026-12-10).

  couplings/eqatmchem_scm_aerosol.esm  eqatmchem_scm_aerosol_step364_mtc_per_call

From the step-364 test (the state and forcing of WRF's capture), with mtc_per_call = 1 and the held diameter
dp_wet_call set on level 1 only, to 1.05 times that test's dp_wet there (a stand-in for the diameter at an ASTEM
call's entry). Expected: dp_wet_mtc is the held value on level 1 and the state's dp_wet (the step-364 test's own
expected values) on level 2, where dp_wet_call is unset (0); Rates.dp_bg, the diameter aerosolmtc's kg are formed
from for every gas, carries the same values. With mtc_per_call = 0 (every other test) nothing changes.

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
    tests[:] = [t for t in tests if t["id"] != tid]
    base = next(t for t in tests if t["id"] == "eqatmchem_scm_aerosol_step364")
    dp = {}
    for a in base["assertions"]:
        if a["variable"] == "Aerosol.dp_wet" and a["coords"]["lev"] in (1, 2):
            dp[(a["coords"]["lev"], a["coords"]["bin"])] = (a["expected"], a["tolerance"])
    assert len(dp) == 2 * NBIN, len(dp)
    po = json.loads(json.dumps(base["parameter_overrides"]))
    ic = json.loads(json.dumps(base["initial_conditions"]))
    po["Aerosol.mtc_per_call"] = 1.0
    call = [[0.0] * NBIN for _ in range(NLEV)]
    for b in range(NBIN):
        call[0][b] = F * dp[(1, b + 1)][0]
    ic["Aerosol.dp_wet_call"] = call
    asserts = []
    for b in range(1, NBIN + 1):
        held = F * dp[(1, b)][0]
        asserts.append(A("Aerosol.dp_wet_mtc", {"lev": 1, "bin": b}, held))
        asserts.append(A("Rates.dp_bg", {"lev": 1, "bin": b, "gas": 4}, held))
        x, tol = dp[(2, b)]
        asserts.append(A("Aerosol.dp_wet_mtc", {"lev": 2, "bin": b}, x, rel=tol["rel"], abs_=tol["abs"]))
        asserts.append(A("Rates.dp_bg", {"lev": 2, "bin": b, "gas": 2}, x, rel=tol["rel"], abs_=tol["abs"]))
    tests.append({
        "id": tid,
        "description": (
            "ASTEM's mass-transfer diameter once per ASTEM call (tools/add_mtc_per_call_tests.py): the step-364 "
            "test state with mtc_per_call = 1 and dp_wet_call set on level 1 to 1.05 times the step-364 test's "
            "dp_wet (a stand-in for the diameter at the call's entry, where WRF-Chem's ASTEM calls aerosolmtc once). "
            "dp_wet_mtc and Rates.dp_bg (what Mtc.kg is formed from) are the held value on level 1 and the state's "
            "dp_wet (the step-364 test's expected values) on level 2, where dp_wet_call is unset."),
        "time_span": base["time_span"], "parameter_overrides": po, "initial_conditions": ic, "assertions": asserts})
    p.write_text(json.dumps(d, indent=2, ensure_ascii=False) + "\n")
    print(tid, len(asserts))


if __name__ == "__main__":
    main()
