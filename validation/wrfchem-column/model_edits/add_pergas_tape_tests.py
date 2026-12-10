"""Add WRF-tape tests of ASTEM's per-gas semi-implicit update (EqWeFiC branch astem-per-gas-update).
Idempotent: tests with ids starting heff_tape_ / pergas_tape_ are replaced.

usage: python3 add_pergas_tape_tests.py <eqwefic dir> [tape]

Source: the ASTEM tape of the instrumented WRF-Chem chem_opt = 170 run, model step 363 (EqWeFiC
step 364).
  components/aerosol/mosaic/astem_liquid_surface_equilibrium.esm: heff_hno3/hcl/nh3 against the
    FXO record's Heff, inputs the FXO state (as tools/fill_astem_tests.py wet_test), water from FXO.
  couplings/mosaic_astem_rates.esm: per sub-step, every bin at the state its flux was formed at
    (FXO), Heff from FXO, dt_sub = dt_semi = the sub-step h (from the SVT records' t_old); expected
    gas_semi = the gas after ASTEM_semi_volatiles' update (the first bin's PH0 gas: later bins'
    PH0 gas already includes form_electrolytes' degassing of the bins before them), and each
    semi-implicit liquid's rate (PH0 aer_l - FXO aer_l)/h. Only "clean" sub-steps: every bin formed
    its flux at the sub-step's own gas and ions (no bin edited before the next formed its flux), and
    no liquid ASTEM skipped although its driving force is nonzero (FORTRAN_BUGS.md B31).
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))  # jedit.py, tape.py
import jedit as J  # noqa: E402
import tape as T  # noqa: E402

root = Path(sys.argv[1])
tp = sys.argv[2] if len(sys.argv) > 2 else T.TAPE
NB = 8
ION = dict(so4=0, no3=1, cl=2, nh4=3, msa=4, co3=5, na=6, ca=7, oin=8)
JNH4NO3, JNH4CL, JHNO3, JHCL, JCACO3 = 4, 5, 17, 18, 21
JC_H, JC_NH4, JA_NO3, JA_CL = 0, 1, 2, 3
GN = {1: "hno3", 2: "hcl", 3: "nh3"}

d = T.read(tape=tp, tags=("AIN", "BIN", "SVT", "SVB", "FXO", "PH0"))


def h_of(lev, s):
    t0 = T.svt(d["SVT"][(lev, s, 0)])["t_old"]
    nxt = (lev, s + 1, 0)
    dt = T.ain(d["AIN"][(lev, 0, 0)])["dt"]
    return (T.svt(d["SVT"][nxt])["t_old"] if nxt in d["SVT"] else dt) - t0


def clean(lev, s, fx):
    g = T.svt(d["SVT"][(lev, s, 0)])["gas"]
    for b, F in fx.items():
        S = T.sb(d["SVB"][(lev, s, b)])
        if F["gas"] != g or F["ions_s"] != S["ions_s"] or F["ions_l"] != S["ions_l"] or F["E_s"] != S["E_s"]:
            return False
    return True


def put(asr, var, coords, val, rel, floor):
    tol = {"rel": rel, "abs": floor} if val != 0 else {"rel": 0.0, "abs": floor}
    x = {"variable": var, "time": 0.0, "expected": float(val), "tolerance": tol}
    if coords:
        x["coords"] = coords
    asr.append(x)


# ------------------------------------------------------------------ Liq heff
heff_tests = []
for (lev, s, b), v in sorted(d["FXO"].items()):
    if lev not in (1, 14, 30, 59) or s != 1:
        continue
    F = T.fxo(v)
    if F["route"] not in (2, 4) or F["E_s"][JCACO3] > 0 or F["water"] <= 0:
        continue
    if not all(F["int_l"][i] for i in (1, 2, 3)):
        continue   # the flux routine left Heff unset where it did not integrate the liquid (B31 bins)
    a = T.ain(d["AIN"][(lev, 0, 0)])
    kg = T.bin_(d["BIN"][(lev, 0, b)])["kg"]
    g, il = F["gas"], F["ions_l"]
    over = {
        "gas_hno3": g[1], "gas_hcl": g[2], "gas_nh3": g[3],
        "kg_hno3": kg[1], "kg_hcl": kg[2], "kg_nh3": kg[3],
        "kel_hno3": F["kel"][1], "kel_hcl": F["kel"][2], "kel_nh3": F["kel"][3],
        "so4_l": il[ION["so4"]], "msa_l": il[ION["msa"]], "nh4_l": il[ION["nh4"]],
        "na_l": il[ION["na"]], "ca_l": il[ION["ca"]], "caco3_s": F["E_s"][JCACO3],
        "mc_h_act": F["mc"][JC_H], "mc_nh4": F["mc"][JC_NH4],
        "ma_no3": F["ma"][JA_NO3], "ma_cl": F["ma"][JA_CL],
        "gam_hno3": F["gam"][JHNO3], "gam_hcl": F["gam"][JHCL], "gam_ratio": F["gam_ratio"],
        "act_nh4no3": F["activity"][JNH4NO3], "act_nh4cl": F["activity"][JNH4CL],
        "keq_nh3_gl": a["keq_gl"][1], "keq_hno3_gl": a["keq_gl"][2], "keq_hcl_gl": a["keq_gl"][3],
        "keq_nh3_ll": a["keq_ll"][1], "k_w": a["keq_ll"][2],
        "kp_nh4no3": a["kp_nh4no3"], "kp_nh4cl": a["kp_nh4cl"],
        "water": F["water"]}
    asr = []
    for i in (1, 2, 3):
        put(asr, f"heff_{GN[i]}", {}, F["heff"][i], 1e-12, 0.0)
    heff_tests.append({
        "id": f"heff_tape_s363_k{lev}_b{b}",
        "description": (f"Effective Henry's constants of the liquid (ASTEM_flux_wet's Heff), WRF-Chem chem_opt = 170 column, "
                        f"model step 363 (EqWeFiC step 364), level {lev}, bin {b}, first ASTEM sub-step (route {F['route']:g}). "
                        "Inputs: the FXO record (the state the flux routine saw, its water and H+ after compute_activities), "
                        "kg and the constants from AIN/BIN. Expected: FXO's Heff, rel 1e-12."),
        "parameter_overrides": over, "time_span": {"start": 0, "end": 1}, "assertions": asr})

# ------------------------------------------------------------------ per-gas update in the rate assembly
pg_tests = []
skipped = []
for lev in sorted({k[0] for k in d["SVT"]}):
    for s in sorted(k[1] for k in d["SVT"] if k[0] == lev):
        fx = {b: T.fxo(d["FXO"][(lev, s, b)]) for b in range(1, NB + 1) if (lev, s, b) in d["FXO"]}
        if not fx or not all((lev, s, b) in d["PH0"] for b in fx):
            continue
        if not clean(lev, s, fx):
            skipped.append((lev, s, "not clean"))
            continue
        b31 = [b for b, F in fx.items() if F["route"] in (2, 4) and any(F["int_l"][i] == 0 and F["df_l"][i] != 0 for i in (1, 2, 3))]
        if b31:
            # never in a test: a liquid ASTEM skipped although its driving force is nonzero (the
            # signed equilibrium test, FORTRAN_BUGS.md B31), an ASTEM solver decision
            skipped.append((lev, s, f"B31 bins {b31}"))
            continue
        a = T.ain(d["AIN"][(lev, 0, 0)])
        B = {b: T.bin_(d["BIN"][(lev, 0, b)]) for b in range(1, NB + 1)}
        S = {b: T.sb(d["SVB"][(lev, s, b)]) for b in range(1, NB + 1)}
        h = h_of(lev, s)
        relhum = float(np.float32(np.float32(a["rh_pc"]) / np.float32(100.0)))
        arr = {k: [] for k in ("state", "num", "dp_wet", "kel", "aer_s", "aer_l", "elec_s", "mc_h", "mc_nh4",
                                "ma_no3", "ma_cl", "gam", "gam_ratio", "activity", "heff_hno3", "heff_hcl", "heff_nh3")}
        for b in range(1, NB + 1):
            Bb = B[b]
            arr["num"].append(Bb["num"])
            arr["dp_wet"].append(Bb["dp_wet"])
            if b in fx:
                F = fx[b]
                arr["state"].append(S[b]["state"])
                arr["kel"].append(list(F["kel"]))
                arr["aer_s"].append(list(F["ions_s"]))
                arr["aer_l"].append(list(F["ions_l"]))
                arr["elec_s"].append(list(F["E_s"]))
                arr["mc_h"].append(F["mc"][JC_H]); arr["mc_nh4"].append(F["mc"][JC_NH4])
                arr["ma_no3"].append(F["ma"][JA_NO3]); arr["ma_cl"].append(F["ma"][JA_CL])
                arr["gam"].append(list(F["gam"])); arr["gam_ratio"].append(F["gam_ratio"])
                arr["activity"].append(list(F["activity"]))
                for i in (1, 2, 3):
                    arr[f"heff_{GN[i]}"].append(F["heff"][i])
            else:
                arr["state"].append(0.0)
                arr["kel"].append([1.0] * 5)
                arr["aer_s"].append([0.0] * 9); arr["aer_l"].append([0.0] * 9); arr["elec_s"].append([0.0] * 22)
                for k in ("mc_h", "mc_nh4", "ma_no3", "ma_cl"):
                    arr[k].append(0.0)
                arr["gam"].append([1.0] * 22); arr["gam_ratio"].append(1.0); arr["activity"].append([0.0] * 22)
                for i in (1, 2, 3):
                    arr[f"heff_{GN[i]}"].append(0.0)
        g = next(iter(fx.values()))["gas"]
        over = {"AstemRates.t_k": a["t_k"], "AstemRates.p_atm": a["p_atm"], "AstemRates.relhum": relhum,
                "AstemRates.gas": [list(g)], "AstemRates.dt_sub": h, "AstemRates.dt_semi": h}
        over.update({f"AstemRates.{k}": [v] for k, v in arr.items()})
        asr = []
        first = min(fx)
        P0 = T.ph(d["PH0"][(lev, s, first)])
        nsemi = 0
        for i in (1, 2, 3):
            tot = g[i] + sum(F["ions_l"][i] + F["ions_s"][i] for F in fx.values())
            put(asr, "AstemRates.gas_semi", {"lev": 1, "gas": i + 1}, P0["gas"][i], 1e-9, 1e-12 * tot)
            for b, F in fx.items():
                if F["int_l"][i] and F["route"] in (2, 4) and F["E_s"][JCACO3] <= 0:
                    P = T.ph(d["PH0"][(lev, s, b)])
                    put(asr, "AstemRates.daer_semi", {"lev": 1, "bin": b, "gas": i + 1},
                        (P["aer_l"][i] - F["ions_l"][i]) / h, 1e-9, 1e-12 * tot / h)
                    nsemi += 1
        pg_tests.append({
            "id": f"pergas_tape_s363_k{lev}_sub{s}",
            "description": (f"ASTEM_semi_volatiles' per-gas update over one sub-step (h = {h:.6g} s = dt_semi = dt_sub), WRF-Chem chem_opt = 170 column, "
                            f"model step 363 (EqWeFiC step 364), level {lev}, sub-step {s}, all 8 bins (routes "
                            f"{''.join(str(int(fx[b]['route'])) if b in fx else '0' for b in range(1, NB + 1))}). Inputs: each bin's FXO record "
                            "(the state its flux was formed at, its Heff), number and wet diameter from BIN, the gas at the sub-step. "
                            "Expected: the gas after the update (the first bin's PH0 gas) and each semi-implicit liquid's change over h "
                            f"((PH0 - FXO aer_l)/h, {nsemi} rows). rel 1e-9, absolute floor 1e-12 of the gas's total (gas plus every bin's "
                            "ions; WRF forms gas' as total minus sums, which rounds at that level)."),
            "parameter_overrides": over, "time_span": {"start": 0, "end": 0}, "assertions": asr})


def install(doc, path, pfxs, tests):
    t = doc.read_text()
    ex = J.get(t, path)
    idx = [i for i, x in enumerate(ex) if x["id"].startswith(pfxs)]
    for i in reversed(idx):
        t = J.list_del(t, path, i)
    t = J.list_insert(t, path, len(ex) - len(idx), tests)
    json.loads(t)
    doc.write_text(t)


install(root / "components/aerosol/mosaic/astem_liquid_surface_equilibrium.esm",
        ["models", "MosaicAstemLiquidSurfaceEquilibrium", "tests"], ("heff_tape_",), heff_tests)
install(root / "couplings/mosaic_astem_rates.esm", ["models", "Tests", "tests"], ("pergas_tape_",), pg_tests)
print(f"{len(heff_tests)} heff tests, {len(pg_tests)} per-gas tests ({sum(len(x['assertions']) for x in pg_tests)} assertions); skipped {len(skipped)}: {skipped[:10]}")
