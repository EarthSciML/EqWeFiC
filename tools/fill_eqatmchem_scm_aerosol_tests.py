#!/usr/bin/env python3
"""Fill the tests of couplings/eqatmchem_scm_aerosol.esm (2026-12-02).

usage: tools/fill_eqatmchem_scm_aerosol_tests.py [--dt-rel R]

Each test is one of couplings/eqatmchem_scm.esm's tests (steps 364 and 1026) with MOSAIC's aerosol as
state: the gas-particle column's inputs there, which WRF handed ASTEM, are turned back into the state
they are formed from (map_mosaic_species, imap = 0, inverted with the MOSAIC dump's cairclm):
r = aer_t/conv1a for the ten components (aer 1-4, 107-112), n = num/cairclm, hysw = water_a_hyst/conv2a.
The aerosol-chemistry column's own inputs (AerChem.r, n, water, hysw) and the gas-particle column's
aer_t, num, dp_wet and water_hyst are dropped from the overrides, since the state now forms them.
Everything else (meteorology, gases, the Kelvin and MESA states, the carried dry diagnostics) is the
eqatmchem_scm test's.

Asserted, with the eqatmchem_scm test's values as WRF's: Aerosol.aer_t (every nonzero total),
Aerosol.num, Aerosol.water_hyst at rel 1e-5 (the eqatmchem_scm tests' bound); Aerosol.dp_wet at
rel 3e-3 (WRF's is formed at ASTEM's opening phase-state pass, the totals are those after
ASTEM_non_volatiles); and Aerosol.dr_astem = daer/conv1a wherever the eqatmchem_scm test asserts
Rates.daer, at rel --dt-rel (default 6e-3: the measured worst is 5.6e-3 at step 364 and 1.5e-3 at
step 1026, median 4e-5 and 9e-7), which the wet diameter's difference sets (the mass-transfer
coefficient is close to linear in it).

Vertical mixing of the particles (dry_dep_driver's vertmx on every aerosol chem species, the
section's deposition velocity as the flux through the ground; Aerosol.dr_mix and dn_mix): every
component and the number of every section on every level against the real64 kernel replay of
vertmx at the test's state with WRF's ekmfull, dryrho, zzfull and zz of the same call
(data/eqwefic/chem170_full/replay_particle_vertmx.py -> replay_mosaic/rom_particles_<step>.json),
the top layer zero as WRF discards it. The replay's deposition velocity is the document's own
(Aerosol.vdep at the test's state, replay_mosaic/particle_vdep_<step>.json, from an esm run): WRF's
ddvel at its vertmx call is formed from the state at another moment of the step, up to 1.4 % apart.
Each bound is absolute (rel 0), the gases' vertmx bound of couplings/eqatmchem_scm.esm: 1e-5 of the
layer's gross vertmx terms (the layer centres from z_at_w against WRF's real32 zz), plus the
replay's resolution (64 ulps of the state over the smallest step times the Romberg gain) and its
own convergence (the last Richardson correction: where a section holds no nitrate or chloride
below some level the true tendency there is exactly zero, and the replay's finite implicit steps
leave up to 1e-24 mol/mol/s that the extrapolation does not remove), plus
twice the stencil applied to the real32 rounding of WRF's rho_phy against this document's 1/alt,
and never below 1e-12 of the quantity's largest |tendency| in the column.
"""
import argparse
import json
from pathlib import Path

import numpy as np

import esm_dump

ROOT = Path(__file__).resolve().parents[1]
DUMPS = Path("/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/dumps/chem170_full_mosaic")
AER_OF_COMP = [1, 2, 3, 107, 4, 108, 109, 110, 111, 112]
COMP_OF_GAS = {1: 1, 2: 2, 3: 3, 4: 5}
DROP = ["GasParticle.aer_t", "GasParticle.num", "GasParticle.dp_wet", "GasParticle.water_hyst",
        "AerChem.r", "AerChem.n", "AerChem.water", "AerChem.hysw"]

REPLAY = Path("/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/chem170_full/replay_mosaic")
LADDER = (0.2, 0.1, 0.05, 0.025)       # replay_column.LADDER


def romberg_gain(n):
    """Sum of |weights| of the Richardson diagonal over n halving steps (replay_column.romberg)."""
    tot = 0.0
    for i in range(n):
        rows = [list(np.eye(n)[i])]
        for j in range(1, n):
            prev = rows[-1]
            rows.append([(2 ** j * prev[q + 1] - prev[q]) / (2 ** j - 1) for q in range(len(prev) - 1)])
        tot += abs(rows[-1][-1])
    return tot


def vertmx_terms(vx, phi, vd, alt):
    """Each layer's gross vertmx terms |flux in| + |flux out| over rho dz at phi (WRF's stencil, the
    deposition flux vd rho phi the lowest layer's lower one), and twice the stencil applied to the
    real32 rounding delta = rho_phy alt - 1 of WRF's density against this document's 1/alt."""
    zf = np.asarray(vx["zzfull"], dtype=float)
    K = np.asarray(vx["ekmfull"], dtype=float)
    rho = np.asarray(vx["dryrho"], dtype=float)
    zz = np.asarray(vx["zz"], dtype=float)
    n = rho.size
    a = np.zeros(n + 1)
    a[1:n] = 0.5 * (rho[1:] + rho[:-1]) / (zz[1:] - zz[:-1]) * K[1:n]
    f = a[1:n] * (phi[1:] - phi[:-1])
    gross = (np.abs(np.append(f, 0.0)) + np.abs(np.insert(f, 0, vd * rho[0] * phi[0]))) / (rho * (zf[1:] - zf[:-1]))
    dphi = phi * (rho * alt - 1.0)
    g = a[1:n] * (dphi[1:] - dphi[:-1])
    met = 2.0 * np.abs((np.append(g, 0.0) - np.insert(g, 0, 0.0)) / (rho * (zf[1:] - zf[:-1])))
    return gross, met


ap = argparse.ArgumentParser()
ap.add_argument("--dt-rel", type=float, default=6e-3)
a = ap.parse_args()

base = json.loads((ROOT / "couplings/eqatmchem_scm.esm").read_text())
docp = ROOT / "couplings/eqatmchem_scm_aerosol.esm"
doc = json.loads(docp.read_text())
tests = []
for t in base["models"]["EqAtmChemScm"]["tests"]:
    step = int(t["id"].rsplit("step", 1)[1])
    cair = np.asarray(json.loads((DUMPS / f"esm_dump_mosaic_{step}.json").read_text())["vars"]["cairclm"]["data"], dtype=float)
    conv1a = cair * 1e6 * 1e9
    conv2a = cair * 1e6 * 18.0 * 1e-3
    po = dict(t["parameter_overrides"])
    aer = np.asarray(po["GasParticle.aer_t"], dtype=float)
    num = np.asarray(po["GasParticle.num"], dtype=float)
    dp = np.asarray(po["GasParticle.dp_wet"], dtype=float)
    wh = np.asarray(po["GasParticle.water_hyst"], dtype=float)
    r = np.stack([aer[:, :, i - 1] / conv1a[:, None] for i in AER_OF_COMP], axis=2)
    n = num / cair[:, None]
    for k in DROP:
        po.pop(k)
    po["Aerosol.hysw"] = (wh / conv2a[:, None]).tolist()
    ic = dict(t["initial_conditions"])
    ic["Aerosol.r"] = r.tolist()
    ic["Aerosol.n"] = n.tolist()
    tol5 = {"rel": 1e-5, "abs": 0.0}
    asr = []
    nz = np.argwhere(aer != 0.0)
    for k, b, i in nz:
        asr.append({"variable": "Aerosol.aer_t", "time": 0.0, "expected": float(aer[k, b, i]), "tolerance": tol5,
                    "coords": {"lev": int(k) + 1, "bin": int(b) + 1, "aer": int(i) + 1}})
    for k in range(num.shape[0]):
        for b in range(num.shape[1]):
            c = {"lev": k + 1, "bin": b + 1}
            asr.append({"variable": "Aerosol.num", "time": 0.0, "expected": float(num[k, b]), "tolerance": tol5, "coords": c})
            asr.append({"variable": "Aerosol.water_hyst", "time": 0.0, "expected": float(wh[k, b]),
                        "tolerance": {"rel": 1e-5, "abs": 1e-22}, "coords": c})
            asr.append({"variable": "Aerosol.dp_wet", "time": 0.0, "expected": float(dp[k, b]),
                        "tolerance": {"rel": 3e-3, "abs": 0.0}, "coords": c})
    nd = 0
    for x in t["assertions"]:
        if x["variable"] != "Rates.daer" or x["coords"]["gas"] not in COMP_OF_GAS:
            continue
        k, b, g = x["coords"]["lev"], x["coords"]["bin"], x["coords"]["gas"]
        exp = x["expected"] / conv1a[k - 1]
        tol = {"rel": a.dt_rel, "abs": x.get("tolerance", {}).get("abs", 0.0) / conv1a[k - 1]}
        asr.append({"variable": "Aerosol.dr_astem", "time": 0.0, "expected": exp, "tolerance": tol,
                    "coords": {"lev": k, "bin": b, "comp": COMP_OF_GAS[g]}})
        nd += 1
    vx = esm_dump.load(f"{DUMPS}/esm_dump_chem_vertmx_{step - 2}.json")["vars"]
    assert int(vx["ktau"]) == step, step
    assert np.array_equal(np.asarray(vx["ekmfull"], dtype=float), np.asarray(po["EqAtmChemScm.exch_h"], dtype=float)), step
    alt = np.asarray(po["EqAtmChemScm.alt_wrf"], dtype=float)
    rom = json.loads((REPLAY / f"rom_particles_{step}.json").read_text())
    vdr = np.asarray(rom["vd"], dtype=float)
    gain = romberg_gain(len(LADDER))
    nm = 0
    for (b, c), tend, corr in zip(rom["quantities"], rom["tend"], rom["last_correction"]):
        phi = r[:, b - 1, c - 1] if c > 0 else n[:, b - 1]
        tend = np.asarray(tend, dtype=float)
        tend[-1] = 0.0                       # WRF discards vertmx's top layer
        gross, met = vertmx_terms(vx, phi, vdr[b - 1], alt)
        noise = 64 * np.finfo(float).eps * np.abs(phi) / min(LADDER) * gain
        floor = 1e-12 * np.max(np.abs(tend))
        for k in range(tend.size):
            bound = 0.0 if k == tend.size - 1 else max(floor, 1e-5 * gross[k] + noise[k] + met[k] + corr[k])
            if c > 0:
                asr.append({"variable": "Aerosol.dr_mix", "time": 0.0, "expected": float(tend[k]),
                            "tolerance": {"rel": 0.0, "abs": float(bound)}, "coords": {"lev": k + 1, "bin": b, "comp": c}})
            else:
                asr.append({"variable": "Aerosol.dn_mix", "time": 0.0, "expected": float(tend[k]),
                            "tolerance": {"rel": 0.0, "abs": float(bound)}, "coords": {"lev": k + 1, "bin": b}})
            nm += 1
    tests.append({
        "id": f"eqatmchem_scm_aerosol_step{step}",
        "description": (f"couplings/eqatmchem_scm.esm test {t['id']} with MOSAIC's aerosol as state, at ASTEM's capture: "
                        "the state is the gas-particle column's inputs there turned back into what they are formed from "
                        "(tools/fill_eqatmchem_scm_aerosol_tests.py; cairclm from dumps/chem170_full_mosaic call "
                        f"{step}). Asserted: the totals, number and hysteresis water formed from the state against "
                        "the ones WRF handed ASTEM (rel 1e-5); the wet diameter (rel 3e-3: WRF's is formed at ASTEM's "
                        "opening phase-state pass); and ASTEM's component tendency dr_astem against WRF's daer/conv1a "
                        f"on the {nd} section rates the eqatmchem_scm test asserts (rel {a.dt_rel:g}, set by the wet "
                        "diameter's difference; measured worst 5.6e-3 at step 364, 1.5e-3 at 1026); and "
                        f"vertical mixing of every component and section number ({nm} values of dr_mix and dn_mix) against "
                        "the real64 vertmx kernel replayed at this state with WRF's K, density and geometry of the same call and "
                        "this document's deposition velocity as the lower boundary (replay_mosaic/rom_particles_"
                        f"{step}.json), absolute bounds of 1e-5 of each layer's gross vertmx terms plus the replay's "
                        "resolution, its last Richardson correction and the real32 density rounding, as the gases'. Real64 meteorology recomputed from real32 WRF, as in eqatmchem_scm."),
        "time_span": t["time_span"],
        "parameter_overrides": po,
        "initial_conditions": ic,
        "assertions": asr,
    })
    print(t["id"], len(asr), "assertions,", nd, "dr_astem,", nm, "mixing")
doc["models"]["Aerosol"]["tests"] = tests
docp.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
