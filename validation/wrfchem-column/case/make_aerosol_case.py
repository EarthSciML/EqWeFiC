#!/usr/bin/env python3
"""Case for EqAtmChem-SCM with MOSAIC's aerosol as state (2026-12-02, session 01DmgNBP; MOSAIC order D168).

usage: make_aerosol_case.py <eqwefic checkout> <case dir> --test <id> [--start test|mosaic-entry|frame] --mode wrf-chem|tolerance
                            [--frame S] [--run-config <run.json>]...
  --mode sets the couplings that differ between the WRF-Chem-rule (validation) and converged tolerance (science)
  runs, via set_case_mode.py: skip_evaporating_liquid, Aerosol.substep_phase_held, the residual coupled into
  Mesa.g and the sulfate-poor threshold xt_poor of the MOSAIC components (2 in all of them in tolerance mode).

1. make_chem_case.py --doc couplings/eqatmchem_scm_aerosol.esm --kelvin (the test's values as the
   document's defaults; Kelvin.aw -> GasParticle.ah2o_a).
2. MESA's unknown mounted as the Kelvin one is: model Mesa of couplings/mosaic_mesa_equilibrium.esm,
   Mesa.elec_s -> GasParticle.elec_s_mesa, GasParticle.mesa_rate -> Mesa.g (S - 1 on the bins mesa_ptc
   decides, 0 elsewhere), Conform.elec -> Mesa.elec_t (its scale), Aerosol.elec_s_insol -> Mesa.elec_s_fixed, Eq.e_salt_max -> Mesa.e_salt_max (its upper bound, D171).
3. The start:
   test          the test's state (ASTEM's capture);
   mosaic-entry  MOSAIC's entry at the test's step, dumps/chem170_full_mosaic call S rsub_in: the
                 aerosol (r, n, hysw) and the four exchanging gases (rsub * 1e6 * conv, conv =
                 1e-6 dens2con_a rho_phy of the dump); mosaic_ref.json gets rsub at entry, after ASTEM
                 (rsub_therm), after section moving, nucleation and coagulation;
   frame         wrfout frame S of chem170_full/run_met for every CBM-Z gas (as chem_frame_case.py)
                 and for the aerosol (r = chem/factaer, n = num/factaernum, hysw likewise);
                 frame_ref.json gets frames S and S+1, gases and aerosol.
"""
import argparse, json, subprocess, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import wrfchem_paths as P  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("src"); ap.add_argument("case")
ap.add_argument("--test", required=True)
ap.add_argument("--start", default="test", choices=["test", "mosaic-entry", "frame"])
ap.add_argument("--frame", type=int, default=None)
ap.add_argument("--run-config", action="append", default=[])
ap.add_argument("--mode", required=True, choices=["wrf-chem", "tolerance"],
                help="the model switches that differ between WRF-Chem-rule and tolerance runs (set_case_mode.py)")
a = ap.parse_args()
if a.start != "test":
    # the WRF-Chem dumps and history of EqWeFiC's data directory (wrfchem_paths: EQWEFIC_DATA)
    DATA = P.data()
    sys.path.insert(0, f"{DATA}/chem170_full")
    from replay_column import KPP2CHEM, DENS2CON_A  # noqa: E402
case = Path(a.case)
step = int(a.test.rsplit("step", 1)[1])
cmd = [sys.executable, str(HERE / "make_chem_case.py"), a.src, a.case, "--doc", "couplings/eqatmchem_scm_aerosol.esm",
       "--test", a.test, "--kelvin"]
for rc in a.run_config:
    cmd += ["--run-config", rc]
subprocess.run(cmd, check=True)

docp = case / "couplings/eqatmchem_scm_aerosol.esm"
doc = json.loads(docp.read_text())
# 2. MESA
doc["models"]["Mesa"] = {"ref": "./mosaic_mesa_equilibrium.esm", "model": "Mesa", "bindings": {"NLEV": "NLEV", "NBIN": "NBIN"}}
doc["coupling"] += [
    {"type": "variable_map", "from": "Mesa.elec_s", "to": "GasParticle.elec_s_mesa", "transform": "param_to_var",
     "description": "MESA's solid: the fifteen salts solved, CaSO4 and CaCO3 with the bin"},
    {"type": "variable_map", "from": "GasParticle.mesa_rate", "to": "Mesa.g", "transform": "param_to_var",
     "description": "the MESA salt rates S - 1 on the bins mesa_ptc decides, constrained to zero with e_salt >= 0"},
    {"type": "variable_map", "from": "Conform.elec", "to": "Mesa.elec_t", "transform": "param_to_var",
     "description": "the total electrolytes, the solve's scale"},
    {"type": "variable_map", "from": "Aerosol.elec_s_insol", "to": "Mesa.elec_s_fixed", "transform": "param_to_var",
     "description": "the insoluble electrolytes"},
    {"type": "variable_map", "from": "Eq.e_salt_max", "to": "Mesa.e_salt_max", "transform": "param_to_var",
     "description": "the most of each salt the bin's totals can form (Eq at the conformed totals): MESA's upper bound (EarthSciIntegrator D171)"},
]
# EqWeFiC mesa-update-restart: the phase update's full deliquescence of sections the sub-step integrated as all solid
AV = doc["models"]["Aerosol"].get("variables", {})
# EqWeFiC tolerance-state-phase: the phase the maps read is phase_solid_jp / phase_mix_jp (held, or the state's)
JP = "phase_solid_jp" if "phase_solid_jp" in AV else "phase_solid_sub"
MJP = "phase_mix_jp" if "phase_mix_jp" in AV else "phase_mix_sub"
if "phase_solid_sub" in AV:
    doc["coupling"].append(
        {"type": "variable_map", "from": f"Aerosol.{JP}", "to": "Mesa.deliquesce", "transform": "param_to_var",
         "description": "the sections the current ASTEM sub-step integrated as all solid, which the phase update "
                        "deliquesces before MESA (Mesa.e_salt_update)"})
# EqWeFiC mixed-solid-reform: a mixed-route section's phase update starts MESA from its re-formed solid salts
if "phase_mix_sub" in doc["models"]["Aerosol"].get("variables", {}):
    doc["coupling"] += [
        {"type": "variable_map", "from": f"Aerosol.{MJP}", "to": "Mesa.reform", "transform": "param_to_var",
         "description": "the mixed-route sections, whose MESA start is the re-formed solid"},
        {"type": "variable_map", "from": "Aerosol.elec_s_reformed", "to": "Mesa.e_salt_reformed",
         "transform": "param_to_var", "description": "the solid salts form_electrolytes(jsolid) re-formed"}]
# GasParticle.elec_s_mesa is now a coupling target: drop the default make_chem_case wrote into the case's mosaic_column.esm
mc = case / "couplings/mosaic_column.esm"
m = json.loads(mc.read_text())
given_mesa = m["models"]["Column"]["variables"]["elec_s_mesa"].pop("default", None)
mc.write_text(json.dumps(m, indent=1))

aer = doc["models"]["Aerosol"]["variables"]
def cbmz_set(sp, val):
    f = case / "couplings/cbmz_column.esm"
    d = json.loads(f.read_text())
    d["models"]["CBMZColumn"]["variables"][sp]["default"] = list(map(float, val))
    f.write_text(json.dumps(d, indent=1))

if a.start == "mosaic-entry":
    dd = json.load(open(f"{DATA}/dumps/chem170_full_mosaic/esm_dump_mosaic_{step}.json"))["vars"]
    L = int(dd["ltot2"]["data"][0])
    nl = len(dd["cairclm"]["data"])
    R = {k: np.asarray(dd[k]["data"], dtype=float).reshape(nl, L) for k in ["rsub_in", "rsub_therm", "ms_rsub_aft", "rsub_newnuc", "rsub_coag"]}
    mp = np.asarray(dd["massptr_aer"]["data"]).reshape(-1, 10) - 1
    nump = np.asarray(dd["numptr_aer"]["data"]) - 1
    hyp = np.asarray(dd["hyswptr_aer"]["data"]) - 1
    wp = np.asarray(dd["waterptr_aer"]["data"]) - 1
    names = [dd["name_%04d" % i]["data"][0] for i in range(1, L + 1)]
    gidx = {g: names.index(g.lower()) for g in ["H2SO4", "HNO3", "HCl", "NH3"]}
    conv = 1e-6 * DENS2CON_A * np.asarray(dd["rho_phy"]["data"], dtype=float)
    def split(x):
        return {"r": np.stack([x[:, mp[b]] for b in range(mp.shape[0])], axis=1).tolist(),
                "n": x[:, nump].tolist(), "hysw": x[:, hyp].tolist(), "water": x[:, wp].tolist(),
                "gas": {g: x[:, i].tolist() for g, i in gidx.items()}}
    ref = {k: split(v) for k, v in R.items()}
    ref["conv"] = conv.tolist(); ref["cair"] = dd["cairclm"]["data"]; ref["step"] = step
    aer["r"]["default"] = ref["rsub_in"]["r"]; aer["n"]["default"] = ref["rsub_in"]["n"]
    aer["hysw"]["default"] = ref["rsub_in"]["hysw"]
    for g, i in gidx.items():
        cbmz_set(g, R["rsub_in"][:, i] * 1e6 * conv)
    (case / "mosaic_ref.json").write_text(json.dumps(ref))
elif a.start == "frame":
    import netCDF4
    S = a.frame if a.frame is not None else step
    k = json.load(open(f"{DATA}/dumps/chem170_full_mosaic/esm_dump_cbmz_kpp_{S}.json"))["vars"]
    conv = 1e-6 * DENS2CON_A * np.asarray(k["rho_phy"]["data"], dtype=float)
    w = netCDF4.Dataset(f"{DATA}/chem170_full/run_met/wrfout_d01_1997-06-20_12:00:00")
    f = case / "couplings/cbmz_column.esm"
    d = json.loads(f.read_text()); var = d["models"]["CBMZColumn"]["variables"]
    ref = {"frame": S, "species": {}, "aerosol": {}}
    for sp, c in KPP2CHEM.items():
        if sp not in var or c not in w.variables:
            continue
        ppmv = np.asarray(w.variables[c][S, :, 0, 0], dtype=float)
        var[sp]["default"] = list(ppmv * conv)
        ref["species"][sp] = {"conv": list(conv), "ppmv_start": list(ppmv),
                              "ppmv_next": list(np.asarray(w.variables[c][S + 1, :, 0, 0], dtype=float))}
    f.write_text(json.dumps(d, indent=1))
    fan = 1000.0 / 28.966
    mw = doc["models"]  # component molar masses from the test (AerChem.mw)
    t = json.loads((case / "case_test.json").read_text())
    tdoc = json.load(open(Path(a.src) / "couplings/eqatmchem_scm_aerosol.esm"))
    test = next(x for x in tdoc["models"]["Aerosol"]["tests"] if x["id"] == a.test)
    mwc = np.asarray(json.load(open(Path(a.src) / "couplings/eqatmchem_scm.esm"))["models"]["EqAtmChemScm"]["tests"][0]["parameter_overrides"]["AerChem.mw"], dtype=float)
    comps = ["so4", "no3", "cl", "co3", "nh4", "na", "ca", "oin", "oc", "bc"]
    def aer_at(fr):
        r = np.zeros((59, 8, 10)); n = np.zeros((59, 8)); h = np.zeros((59, 8)); wa = np.zeros((59, 8))
        for b in range(8):
            for c, nm in enumerate(comps):
                r[:, b, c] = np.asarray(w.variables[f"{nm}_a{b+1:02d}"][fr, :, 0, 0], dtype=float) / (fan * 1e6 * mwc[c])
            n[:, b] = np.asarray(w.variables[f"num_a{b+1:02d}"][fr, :, 0, 0], dtype=float) / fan
            h[:, b] = np.asarray(w.variables[f"hysw_a{b+1:02d}"][fr, :, 0, 0], dtype=float) / (fan * 1e6 * 18.016)
            wa[:, b] = np.asarray(w.variables[f"water_a{b+1:02d}"][fr, :, 0, 0], dtype=float) / (fan * 1e6 * 18.016)
        return {"r": r.tolist(), "n": n.tolist(), "hysw": h.tolist(), "water": wa.tolist()}
    ref["aerosol"] = {"start": aer_at(S), "next": aer_at(S + 1)}
    aer["r"]["default"] = ref["aerosol"]["start"]["r"]; aer["n"]["default"] = ref["aerosol"]["start"]["n"]
    aer["hysw"]["default"] = ref["aerosol"]["start"]["hysw"]
    (case / "frame_ref.json").write_text(json.dumps(ref))
docp.write_text(json.dumps(doc, indent=1))
print("start", a.start, "; MESA mounted; given elec_s_mesa dropped:", given_mesa is not None)
# 4. The mode's model switches (Rates.skip_evaporating_liquid, Aerosol.substep_phase_held, the components' xt_poor) as couplings
subprocess.run([sys.executable, str(HERE / "set_case_mode.py"), a.case, a.mode], check=True)
