"""Assertions of aerosol_phase_state.esm's Kelvin pass (aw_pass, aw_start, kelvin_toler) on its WRF-Chem records.

usage: python3 tools/fill_kelvin_pass_tests.py   (from the repository root; idempotent)

The phase-state tests are aerosol_phase_state calls captured from WRF-Chem (col_*: the chem170 column's
esm_ps_* hooks; r_*: hand-specified bins run through the same Fortran), each evaluated at the water
activity the Fortran's Kelvin loop stopped at, and for the calls that took two passes also at the first
iterate aw0 (the *_it1 tests). The loop's procedure then gives, on the same records:
  - at the stop (every test that is not *_it1): aw_pass = ah2o_a, the pass keeps the water activity
    (the relative update is within kelvin_toler, or the bin is all solid, as in col_s60_lev59_bin2_c1
    and r_crhkel, where the second pass ends all solid);
  - at the first iterate of a two-pass call (*_it1): aw_pass = the water activity the Fortran moved to,
    the ah2o_a of the matching stop test, and aw_start = aw0 = ah2o_a there;
  - kelvin_toler = 1e-2 below 99% relative humidity, 1e-6 above (r_liq995, three passes).
"""
import json
import re
from pathlib import Path

P = Path("components/aerosol/mosaic/aerosol_phase_state.esm")
NEW = {"aw_pass", "aw_start", "kelvin_toler"}
doc = json.loads(P.read_text())
m = next(iter(doc["models"].values()))
tests = {t["id"]: t for t in m["tests"]}


def a(var, expected, rel, coords=True):
    x = {"variable": var, "time": 0.0, "expected": expected, "tolerance": {"rel": rel, "abs": 0.0}}
    if coords:
        x["coords"] = {"lev": 1, "bin": 1}
    else:
        x["coords"] = {"lev": 1}
    return x


n = 0
for t in m["tests"]:
    if not (t["id"].startswith("col_") or t["id"].startswith("r_")):
        continue
    t["assertions"] = [x for x in t["assertions"] if x["variable"] not in NEW]
    po = t["parameter_overrides"]
    aw = po["ah2o_a"]
    passes = int(re.search(r"(\d+) Kelvin pass\(es\)", t["description"]).group(1))
    if t["id"].endswith("_it1"):
        assert passes == 2, t["id"]
        final = tests[t["id"][:-4]]["parameter_overrides"]["ah2o_a"]
        t["assertions"] += [a("aw_pass", final, 1e-9), a("aw_start", aw, 1e-12)]
    else:
        t["assertions"].append(a("aw_pass", aw, 1e-12))
    tol = 0.009999999776482582 if po["rh_pc"] <= 99.0 else 9.999999974752427e-07
    t["assertions"].append(a("kelvin_toler", tol, 1e-12, coords=False))
    n += 1
P.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
print(f"{n} tests")
