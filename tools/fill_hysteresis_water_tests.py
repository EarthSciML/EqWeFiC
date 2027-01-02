#!/usr/bin/env python3
"""Fill the inline tests of the hysteresis water in couplings/eqatmchem_scm_aerosol.esm (the state Aerosol.hysw).

    python3 tools/fill_hysteresis_water_tests.py --esm <the esm command>     (idempotent)

What the gas-particle exchange leaves (Aerosol.hysw_end), on step 364's column:
  ..._step364_hysteresis_store     The particles as WRF-Chem's ASTEM left them (the mosaic dump's ms_rsub_bef, before section
                                   moving). Expected is the hysteresis water WRF-Chem stored with them: 0 where the section is
                                   on the lower leg, the water at water activity 0.6 where it is on the upper.
  ..._step364_hysteresis_held      The phase held over the sub-steps (substep_phase_held = 1), with the leg given: up in the
                                   odd sections, down in the even ones. Expected is the leg held, whatever the state's.
What carries it, with a hysteresis water of one millionth of the section's sulfate, so that each expected tendency is that
fraction of sulfate's:
  ..._step364_hysteresis_carried   Vertical mixing and dry deposition, against the replay of WRF's vertmx that the sulfate is
                                   asserted against in ..._step364; coagulation and section moving, against the document's
                                   own tendencies of sulfate, which this script has the esm command evaluate; rain, against
                                   the arithmetic of chem/module_wetdep_ls.F that the sulfate is asserted against in
                                   ..._step364_rain_scavenging, whose cloud and rain the test has.
"""
import argparse
import copy
import json
from pathlib import Path
import re
import subprocess

import numpy as np

DOC = Path(__file__).resolve().parents[1] / "couplings" / "eqatmchem_scm_aerosol.esm"
DUMP = Path("/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/dumps/chem170_full_mosaic/esm_dump_mosaic_364.json")
BASE = "eqatmchem_scm_aerosol_step364"
FRACTION = 1e-6
SO4 = 1                              # the component of sulfate
LEVELS = (1, 2, 5, 10, 20, 45)       # of the assertions that do not need every level
# With so little hysteresis water the sections that were liquid at the ground are on the lower leg, so their size and with it
# their deposition velocity is not the replay's. These sections hold no hysteresis water in WRF-Chem's state either.
COARSE = (6, 7, 8)


def dump():
    """The particles at ASTEM's end: mole fractions [lev, bin, comp], numbers and hysteresis water [lev, bin]."""
    m = json.loads(DUMP.read_text())["vars"]
    a = lambda k: np.array(m[k]["data"], dtype=float).reshape(m[k]["shape"], order="F")
    x, comp = a("ms_rsub_bef").T, a("massptr_aer").astype(int) - 1
    at = lambda k: x[:, a(k).astype(int) - 1]
    return np.stack([x[:, comp[:10, b]] for b in range(comp.shape[1])], axis=1), at("numptr_aer"), at("hyswptr_aer")


def check(variable, lev, b, expected, rel, abs_=0.0, **more):
    return {"variable": variable, "time": 0.0, "expected": float(expected), "tolerance": {"rel": rel, "abs": abs_},
            "coords": {"lev": lev, "bin": b, **more}}


def evaluate(esm, doc, test):
    """The values of a test's assertions, which expect 0: esm reports each one that is not."""
    probe = DOC.with_name("hysteresis_probe.esm")
    d = copy.deepcopy(doc)
    d["models"]["Aerosol"]["tests"] = [test]
    try:
        probe.write_text(json.dumps(d))
        out = subprocess.run([esm, "test", "-v", "--filter", test["id"], str(probe)], capture_output=True, text=True).stdout
    finally:
        probe.unlink(missing_ok=True)
    found = re.findall(r"(PASS|FAIL)\s+\S+\[(\d+)\][^\n]*(?:\n\s+actual=(\S+))?", out)
    v = {int(i): float(x) if r == "FAIL" else 0.0 for r, i, x in found}
    n = len(test["assertions"])
    if sorted(v) != list(range(1, n + 1)):
        raise SystemExit(f"{esm} reported {len(v)} of {n} assertions of {test['id']}:\n{out[-2000:]}")
    return [v[i + 1] for i in range(n)]


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--esm", required=True)
    a = p.parse_args()
    doc = json.loads(DOC.read_text())
    model = doc["models"]["Aerosol"]
    tests = {t["id"]: t for t in model["tests"]}

    def new(name, source, description, initial=(), parameters=()):
        t = copy.deepcopy({k: v for k, v in tests[source].items() if k != "assertions"})
        t.update(id=f"{BASE}_hysteresis_{name}", description=f"{description} (tools/fill_hysteresis_water_tests.py).", assertions=[])
        t["initial_conditions"].update(initial)
        t["parameter_overrides"].update(parameters)
        return t

    def as_sulfate(variable, source, of, levels=None):
        """The assertions on sulfate's tendency `of` in a test, for the hysteresis water's `variable`."""
        return [check(variable, x["coords"]["lev"], x["coords"]["bin"], FRACTION * x["expected"],
                      x["tolerance"].get("rel", 0.0), FRACTION * x["tolerance"].get("abs", 0.0))
                for x in tests[source]["assertions"]
                if x["variable"] == of and x["coords"]["comp"] == SO4 and (levels is None or x["coords"]["lev"] in levels)]

    r, n, hysw = dump()
    nlev, nbin = n.shape
    cells = [(k + 1, b + 1) for k in range(nlev) for b in range(nbin)]
    wet = hysw > 1e-24               # the sections of the empty upper levels hold 1.6e-25 of every species: no water
    store = new("store", BASE, (
        "The hysteresis water that the gas-particle exchange leaves, on both legs. The particles are those that WRF-Chem's "
        "ASTEM left at step 364, before section moving; expected is the hysteresis water it stored with them: the water at "
        f"water activity 0.6 in the {wet.sum()} sections on the upper leg, 0 in the other {(~wet).sum()}"),
        {"Aerosol.r": r.tolist(), "Aerosol.n": n.tolist()})
    store["assertions"] = [check("Aerosol.hysw_end", k, b, *((hysw[k - 1, b - 1], 1e-6) if wet[k - 1, b - 1] else (0.0, 0.0)))
                           for k, b in cells]

    up = np.zeros((nlev, nbin))
    up[:, ::2] = 1.0
    held = new("held", BASE, (
        "With the phase held over the sub-steps, as WRF-Chem holds it, the hysteresis leg is the one held (here up in the odd "
        "sections and down in the even ones) and not the one of the state at the end. At the step-364 state"),
        {"Aerosol.phase_jhyst_stored": up.tolist()}, {"Aerosol.substep_phase_held": 1.0})
    held["assertions"] = [check("Aerosol.jhyst_end", k, b, up[k - 1, b - 1], 0.0) for k, b in cells if k in LEVELS] + \
        [check("Aerosol.hysw_end", k, b, 0.0, 0.0) for k, b in cells if k in LEVELS and b % 2 == 0]

    so4 = np.array(tests[BASE]["initial_conditions"]["Aerosol.r"])[:, :, SO4 - 1]
    growth = tests[f"{BASE}_section_moving_growth"]["parameter_overrides"]
    carried = new("carried", f"{BASE}_rain_scavenging", (
        "The processes that carry the hysteresis water with the particles, under the cloud and rain of "
        "eqatmchem_scm_aerosol_step364_rain_scavenging and with the growth of "
        "eqatmchem_scm_aerosol_step364_section_moving_growth. Each section holds one millionth of its sulfate as hysteresis "
        "water, so each tendency is that fraction of sulfate's: of the replay of WRF's vertmx for vertical mixing with dry "
        "deposition, of the document's own rates for coagulation and section moving, of wetdep_ls's arithmetic for rain"),
        {"Aerosol.hysw": (FRACTION * so4).tolist()}, {k: growth[k] for k in ("Aerosol.r_grown", "Aerosol.dt_grown")})
    probe = {**carried, "assertions": [check(v, k, b, 0.0, 0.0, **{i: SO4}) for v, i in
                                       (("Aerosol.dq_coag", "cq"), ("Aerosol.dr_secmove", "comp")) for k, b in cells]}
    coag, moved = np.array(evaluate(a.esm, doc, probe)).reshape(2, nlev, nbin)
    carried["assertions"] = (
        [x for x in as_sulfate("Aerosol.dhysw_mix", BASE, "Aerosol.dr_mix", LEVELS)
         if x["coords"]["lev"] > 1 or x["coords"]["bin"] in COARSE]
        + [check("Aerosol.dhysw_coag", k, b, FRACTION * coag[k - 1, b - 1], 1e-10) for k, b in cells if k in LEVELS]
        + [check("Aerosol.dhysw_secmove", k, b, FRACTION * moved[k - 1, b - 1], 1e-10) for k, b in cells if moved[k - 1, b - 1] != 0]
        + as_sulfate("Aerosol.dhysw_wet", f"{BASE}_rain_scavenging", "Aerosol.dr_wet"))

    ours = [store, held, carried]
    model["tests"] = [t for t in model["tests"] if t["id"] not in {o["id"] for o in ours}] + ours
    DOC.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
    print(", ".join(f"{t['id'][len(BASE) + 1:]} {len(t['assertions'])}" for t in ours))


if __name__ == "__main__":
    main()
