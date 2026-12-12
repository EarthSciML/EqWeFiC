"""Add the hand tests of dry_dep_driver's epsilc floor and of conform's carbonate write-back (2026-12-10).

  couplings/eqatmchem_scm_aerosol.esm  eqatmchem_scm_aerosol_step364_carbonate_floor
  couplings/cbmz_column.esm            cbmz_column_step364_mix_floor

Both start from the step-364 test of their file (the state and forcing of WRF's capture) and change a few cells:

aerosol: carbonate at epsilc (WRF's floor value, 1e-16 ug/kg) on every section of level 1; calcium on section 8 of
level 1 (sulfate-poor, X_T 2.3) raised to SO4 + NO3/2 + 1e-12 mol/mol, so CaSO4 takes the sulfate, Ca(NO3)2 the
nitrate, and 1e-12 mol/mol of calcium is left for CaCO3 (no chloride there; NaCl takes the sodium); OIN of
level 2 section 1 at -1e-20, BC of the top level's section 1 at 0, the number of level 3 section 2 at 0; and
mix_floor = 1. Expected, by the routines' own definitions (module_mosaic_therm.F form_caco3 and the salt order of
conform_electrolytes / form_electrolytes, dry_dep_driver.F's max(epsilc, chem) with mapaer_tofrom_host's
factors): r_conformed and r_formed carbonate 0 on sections 1-7 (CaSO4 takes all the calcium) and 1e-12 on
section 8; r_mixfloor OIN = epsilc / (factaernum 1e6 mw_oin) on level 2, BC = 0 on the top level (not written
back), SO4 unchanged where it is above the floor; n_mixfloor = epsilc / factaernum; mixing_ratio's top-level BC
= epsilc / (factaernum 1e6 mw_bc) factgas (vertmx's input is floored at every level).

cbmz: NH3 at -1000 molec/cm3 on level 3, H2SO4 at 0 on the top level, mix_floor = 1. Expected:
NH3_mixfloor = epsilc conv on level 3 and NH3 itself on level 4; H2SO4_mixfloor = 0 on the top level;
mixing_ratio's top-level H2SO4 = epsilc (ppmv), and level 3's NH3 the unfloored -1000/conv.

    python3 tools/add_mix_fidelity_tests.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import esm_compact_json  # noqa: E402

EPSILC = 1e-16
FACTAERNUM = 1000.0 / 28.966
UG_PER_G = 1.0e6
FACTGAS = 1.0e6
DENS2CON_A = 2.078702378710519e+19
PPMV = 1e-06
NLEV = 59
SO4, NO3, CL, CO3, NH4, NA, CA, OIN, OC, BC = range(10)


def A(var, coords, expected, rel=1e-12, abs_=0.0):
    return {"variable": var, "time": 0.0, "expected": expected, "tolerance": {"rel": rel, "abs": abs_},
            "coords": coords}


def aerosol():
    p = Path("couplings/eqatmchem_scm_aerosol.esm")
    d = json.load(open(p))
    tests = d["models"]["Aerosol"]["tests"]
    tid = "eqatmchem_scm_aerosol_step364_carbonate_floor"
    tests[:] = [t for t in tests if t["id"] != tid]
    base = next(t for t in tests if t["id"] == "eqatmchem_scm_aerosol_step364")
    po = json.loads(json.dumps(base["parameter_overrides"]))
    ic = json.loads(json.dumps(base["initial_conditions"]))
    mw = po["AerChem.mw"]
    r, n = ic["Aerosol.r"], ic["Aerosol.n"]
    eps = lambda c: EPSILC / (FACTAERNUM * UG_PER_G * mw[c])
    for b in range(8):
        r[0][b][CO3] = eps(CO3)
    s8 = r[0][7]
    assert s8[CL] == 0.0 and s8[SO4] > 0 and s8[NO3] > 0
    xt = (s8[NH4] + s8[NA] + 2 * s8[CA]) / s8[SO4]
    assert xt >= 2, xt
    delta = 1e-12
    s8[CA] = s8[SO4] + 0.5 * s8[NO3] + delta
    for b in range(7):
        assert r[0][b][CA] < r[0][b][SO4]
    r[1][0][OIN] = -1e-20
    r[NLEV - 1][0][BC] = 0.0
    n[2][1] = 0.0
    po["Aerosol.mix_floor"] = 1.0
    asserts = []
    for b in range(1, 8):
        for v in ("Aerosol.r_conformed", "Aerosol.r_formed"):
            asserts.append(A(v, {"lev": 1, "bin": b, "comp": 4}, 0.0, rel=0.0, abs_=1e-40))
    for v in ("Aerosol.r_conformed", "Aerosol.r_formed"):
        asserts.append(A(v, {"lev": 1, "bin": 8, "comp": 4}, delta, rel=1e-9))
    asserts += [
        A("Aerosol.r_mixfloor", {"lev": 2, "bin": 1, "comp": OIN + 1}, eps(OIN)),
        A("Aerosol.r_mixfloor", {"lev": NLEV, "bin": 1, "comp": BC + 1}, 0.0, rel=0.0, abs_=0.0),
        A("Aerosol.r_mixfloor", {"lev": 1, "bin": 1, "comp": SO4 + 1}, r[0][0][SO4], rel=0.0),
        A("Aerosol.r_mixfloor", {"lev": 1, "bin": 3, "comp": CO3 + 1}, eps(CO3)),
        A("Aerosol.n_mixfloor", {"lev": 3, "bin": 2}, EPSILC / FACTAERNUM),
        A("Aerosol.n_mixfloor", {"lev": 3, "bin": 3}, n[2][2], rel=0.0),
        A("Aerosol.mixing_ratio", {"lev": NLEV, "mixed_particle": BC * 8 + 1}, eps(BC) * FACTGAS),
        A("Aerosol.mixing_ratio", {"lev": 2, "mixed_particle": OIN * 8 + 1}, -1e-20 * FACTGAS),
    ]
    tests.append({
        "id": tid,
        "description": (
            "Dry_dep_driver's epsilc floor and conform's carbonate (tools/add_mix_fidelity_tests.py): the step-364 "
            "test state with carbonate at epsilc (1e-16 ug/kg, WRF's floor value) on every section of level 1, "
            "the calcium of level 1 section 8 (sulfate-poor) raised to SO4 + NO3/2 + 1e-12 mol/mol, OIN of level 2 "
            "section 1 at -1e-20, BC of the top level's section 1 at 0, the number of level 3 section 2 at 0, and "
            "mix_floor = 1. conform_electrolytes and form_electrolytes leave carbonate = CaCO3 = the calcium no "
            "earlier salt took: 0 on sections 1-7 (CaSO4 takes it all), 1e-12 on section 8 (after CaSO4 and "
            "Ca(NO3)2; no chloride), and r_conformed and r_formed write it back. The floor max(epsilc, chem), in "
            "r's units epsilc / (factaernum 1e6 mw): r_mixfloor floors level 2's OIN, leaves the top level (not "
            "written back) and every value above the floor; n_mixfloor floors the number at epsilc / factaernum; "
            "with mix_floor = 1 mixing_ratio's top level is floored (vertmx's input) and level 2 is the state."),
        "time_span": base["time_span"], "parameter_overrides": po, "initial_conditions": ic, "assertions": asserts})
    p.write_text(json.dumps(d, indent=2, ensure_ascii=False) + "\n")
    print(tid, len(asserts))


def cbmz():
    p = Path("couplings/cbmz_column.esm")
    d = json.load(open(p))
    m = d["models"]["CBMZColumn"]
    tests = m["tests"]
    tid = "cbmz_column_step364_mix_floor"
    tests[:] = [t for t in tests if t["id"] != tid]
    base = next(t for t in tests if t["id"] == "chem170_full_step364")
    po = json.loads(json.dumps(base["parameter_overrides"]))
    ic = json.loads(json.dumps(base["initial_conditions"]))
    rho = po["CBMZColumn.rho"]
    conv = lambda k: PPMV * (DENS2CON_A * rho[k - 1])
    mr = next(e for e in m["equations"] if e["lhs"] == "mixing_ratio")["rhs"]["values"]
    gases = []
    for v in mr:
        x = v["expr"]
        while x.get("op") == "ifelse":
            x = x["args"][2]
        gases.append(x["args"][0]["args"][0])
    s_nh3, s_h2so4 = gases.index("NH3") + 1, gases.index("H2SO4") + 1
    ic["CBMZColumn.NH3"][2] = -1000.0
    ic["CBMZColumn.H2SO4"][NLEV - 1] = 0.0
    po["CBMZColumn.mix_floor"] = 1.0
    asserts = [
        A("CBMZColumn.NH3_mixfloor", {"lev": 3}, EPSILC * conv(3)),
        A("CBMZColumn.NH3_mixfloor", {"lev": 4}, ic["CBMZColumn.NH3"][3], rel=0.0),
        A("CBMZColumn.H2SO4_mixfloor", {"lev": NLEV}, 0.0, rel=0.0, abs_=0.0),
        A("CBMZColumn.H2SO4_mixfloor", {"lev": 1}, ic["CBMZColumn.H2SO4"][0], rel=0.0),
        A("CBMZColumn.mixing_ratio", {"lev": NLEV, "mixed_gas": s_h2so4}, EPSILC),
        A("CBMZColumn.mixing_ratio", {"lev": 3, "mixed_gas": s_nh3}, -1000.0 / conv(3)),
    ]
    tests.append({
        "id": tid,
        "description": (
            "Dry_dep_driver's epsilc floor on the gases (tools/add_mix_fidelity_tests.py): test "
            "chem170_full_step364 with NH3 at -1000 molec/cm3 on level 3, H2SO4 at 0 on the top level and "
            "mix_floor = 1. <G>_mixfloor = max(epsilc conv, G) below the top: level 3's NH3 is floored at "
            "1e-16 ppmv, level 4's and level 1's values are unchanged, and the top level is left as it is (not "
            "written back); mixing_ratio, vertmx's input, is floored at the top (1e-16 ppmv) and is the state below."),
        "time_span": base["time_span"], "parameter_overrides": po, "initial_conditions": ic, "assertions": asserts})
    p.write_text(esm_compact_json.dumps(d) + "\n")
    print(tid, len(asserts))


if __name__ == "__main__":
    aerosol()
    cbmz()
