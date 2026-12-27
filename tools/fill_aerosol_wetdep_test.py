#!/usr/bin/env python3
"""Fill the inline test of the particles' rain scavenging in couplings/eqatmchem_scm_aerosol.esm.

The column is step 364's (its particle state, and WRF's density and face heights from couplings/eqatmchem_scm.esm's test
of that step). That step has no cloud and no rain, so cloud water, updraft and rain are prescribed here. The expected
tendencies are chem/module_wetdep_ls.F's arithmetic, written out below, on chem's units, brought back to mole
fractions. The component's own tests are against the Fortran.

    python3 tools/fill_aerosol_wetdep_test.py
"""
import json
from pathlib import Path

import numpy as np

C = Path(__file__).resolve().parents[1] / "couplings"
DOC, ID = C / "eqatmchem_scm_aerosol.esm", "eqatmchem_scm_aerosol_step364_rain_scavenging"
FACTAER, AVOGADRO, ALPHA = 1000.0 / 28.966, 6.02252e23, 0.5


def wetdep(chem, qc, rho, w, dz, rain, dt):
    """wetdep_ls for one aerosol species: chem after the step."""
    n, out = len(chem), chem.copy()
    flux = np.maximum(0.0, qc * rho * w * dz)[:n - 1].sum()
    if not (rain > 1e-10 and (chem * rho)[:n - 1].sum() > 1e-10 and flux > 1e-10):
        return out
    frc = max(1e-6, min(rain / dt / flux, 0.005))
    for k in range(n - 2):
        if chem[k] > 1e-16 and qc[k] > 0:
            f = max(0.0, frc * rho[k] * dz[k] * w[k])
            out[k] = max(1e-16, chem[k] - ALPHA * f / (1 + f) * chem[k])
    return out


def main():
    text = DOC.read_text()
    doc = json.loads(text)
    tests = doc["models"]["Aerosol"]["tests"]
    src = next(t for t in tests if t["id"] == "eqatmchem_scm_aerosol_step364_water_zsr")
    met = next(t for t in json.loads((C / "eqatmchem_scm.esm").read_text())["models"]["EqAtmChemScm"]["tests"]
               if t["id"] == "eqatmchem_scm_step364")
    ref = {v: np.array([a["expected"] for a in sorted((a for a in met["assertions"] if a["variable"] == v),
                                                      key=lambda a: next(iter(a["coords"].values())))])
           for v in ("ChemMet.rho", "Geo.z_w")}
    rho, dz = ref["ChemMet.rho"], np.diff(ref["Geo.z_w"])
    n = rho.size
    # a cloud on levels 11-30 with an updraft, a layer of downdraft in it, and updraft without cloud above it
    lev = np.arange(1, n + 1)
    qc = np.where((lev >= 11) & (lev <= 30), 4e-4, 0.0)
    w = np.where((lev >= 8) & (lev <= 35), 0.05 * (lev - 7) / 10, 0.0)
    w[19] = -0.1
    qc[n - 1], w[n - 1] = 1e-4, 0.2      # the top layer is outside the column's sum and never scavenged
    rain, dt = 0.05, 60.0
    po = dict(src["parameter_overrides"], **{"EqAtmChemScm.qc": qc.tolist(), "EqAtmChemScm.w": w.tolist(),
                                             "EqAtmChemScm.rainncv": rain, "CBMZColumn.dt": dt})
    ic, mw = src["initial_conditions"], np.array(po["AerChem.mw"])
    r, num = np.array(ic["Aerosol.r"]), np.array(ic["Aerosol.n"])
    asserts = []

    def check(var, x, scale, coords):
        d = (wetdep(x * scale, qc, rho, w, dz, rain, dt) - x * scale) / dt / scale
        for k in (8, 11, 15, 20, 30, 33, n):
            asserts.append({"variable": var, "time": 0.0, "expected": float(d[k - 1]),
                            "tolerance": {"rel": 1e-5, "abs": 0.0}, "coords": {"lev": k, **coords}})

    for b in (1, 4, 8):
        for c in (1, 2, 5, 9):
            check("Aerosol.dr_wet", r[:, b - 1, c - 1], FACTAER * 1e6 * mw[c - 1], {"bin": b, "comp": c})
        check("Aerosol.dn_wet", num[:, b - 1], FACTAER, {"bin": b})
    assert min(a["expected"] for a in asserts) < 0
    new = {"id": ID, "description": (
        "Rain scavenging of the particles (dr_wet, dn_wet). Step 364's particle state, density and face heights with a "
        "prescribed cloud (levels 11-30), updraft (a downdraft at level 20) and 0.05 mm of rain in 60 s. Expected: "
        "chem/module_wetdep_ls.F's arithmetic at alpha 0.5 on chem's units. Zero below and above the cloud, in the "
        "downdraft and in the top layer (tools/fill_aerosol_wetdep_test.py)."),
        "time_span": src["time_span"], "parameter_overrides": po, "initial_conditions": ic, "assertions": asserts}
    doc["models"]["Aerosol"]["tests"] = [t for t in tests if t["id"] != ID] + [new]
    DOC.write_text(json.dumps(doc, indent=2, ensure_ascii="\\u" in text) + "\n")
    print(ID, len(asserts), "assertions, largest removal per second", min(a["expected"] for a in asserts))


main()
