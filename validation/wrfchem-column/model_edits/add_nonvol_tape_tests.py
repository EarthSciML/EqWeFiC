"""Add WRF-tape tests of the non-volatile stage (ASTEM_non_volatiles over one chemistry step) to
couplings/mosaic_astem_rates.esm. Idempotent: tests with ids starting nonvol_tape_ are replaced.

usage: python3 add_nonvol_tape_tests.py <eqwefic dir> [tape]

Source: the ASTEM tape of the instrumented WRF-Chem (chem_opt = 170) run, model step 363
(EqWeFiC step 364): per level the AIN record (temperature, pressure, gas and dtchem at ASTEM
entry) and the BIN records (each section's state, number, wet diameter, Kelvin factors,
ions and total electrolytes after aerosolmtc); expected values are the changes ASTEM made
before its first semi-volatile sub-step: (SVB ions_t - BIN ions_t)/dtchem per section and
(SVT gas - AIN gas)/dtchem per gas, i.e. ASTEM_non_volatiles' own result (nothing else runs
between those records).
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
DOC = root / "couplings" / "mosaic_astem_rates.esm"
LEVELS = (1, 10, 11, 25, 40, 59)
NB = 8
PFX = "nonvol_tape_"

d = T.read(tape=tp, tags=("AIN", "BIN", "SVT", "SVB"))
tests = []
for lev in LEVELS:
    a = T.ain(d["AIN"][(lev, 0, 0)])
    dt = a["dt"]
    B = {b: T.bin_(d["BIN"][(lev, 0, b)]) for b in range(1, NB + 1)}
    s1 = T.svt(d["SVT"][(lev, 1, 0)])
    S = {b: T.sb(d["SVB"][(lev, 1, b)]) for b in range(1, NB + 1)}
    relhum = float(np.float32(np.float32(a["rh_pc"]) / np.float32(100.0)))
    over = {
        "AstemRates.t_k": a["t_k"], "AstemRates.p_atm": a["p_atm"], "AstemRates.relhum": relhum,
        "AstemRates.state": [[B[b]["state"] for b in B]],
        "AstemRates.num": [[B[b]["num"] for b in B]],
        "AstemRates.dp_wet": [[B[b]["dp_wet"] for b in B]],
        "AstemRates.kel": [[list(B[b]["kel"]) for b in B]],
        "AstemRates.aer_s": [[list(B[b]["ions_s"]) for b in B]],
        "AstemRates.aer_l": [[list(B[b]["ions_l"]) for b in B]],
        "AstemRates.elec_s": [[list(B[b]["E_s"]) for b in B]],
        "AstemRates.gas": [list(a["gas"])],
        "NonVol.elec_t": [[list(B[b]["E_t"]) for b in B]],
        "NonVol.dt_nv": dt,
    }
    asr = []

    def put(var, coords, val, scale):
        tol = {"rel": 1e-9, "abs": 1e-13 * scale} if val != 0 else {"rel": 0.0, "abs": 0.0}
        asr.append({"variable": var, "time": 0.0, "expected": float(val), "tolerance": tol, "coords": coords})

    nh4_rows = 0
    for b in range(1, NB + 1):
        for g, ion in ((1, 0), (4, 3)):
            delta = S[b]["ions_t"][ion] - B[b]["ions_t"][ion]
            put("NonVol.daer", {"lev": 1, "bin": b, "gas": g}, delta / dt, max(abs(S[b]["ions_t"][ion]), 1e-30) / dt)
            nh4_rows += (g == 4 and delta != 0)
        assert a["gas"][4] == 0.0
        put("NonVol.daer", {"lev": 1, "bin": b, "gas": 5}, 0.0, 1.0)
    for g in (1, 4):
        put("NonVol.dgas", {"lev": 1, "gas": g}, (s1["gas"][g - 1] - a["gas"][g - 1]) / dt, max(abs(a["gas"][g - 1]), 1e-30) / dt)
    blocked = [b for b in B if B[b]["state"] != 0 and any(B[b]["E_t"][j - 1] != 0 for j in (11, 12, 13, 14, 22))]
    tests.append({
        "id": f"{PFX}lev{lev}",
        "description": (f"ASTEM_non_volatiles over one chemistry step (dtchem = {dt:g} s, NonVol.dt_nv), WRF-Chem chem_opt = 170 column, "
                        f"model step 363 (EqWeFiC step 364), level {lev}, all 8 sections. Inputs: AIN (temperature, pressure, gas at ASTEM entry) "
                        f"and BIN (section state, number, wet diameter, Kelvin factors, ions, total electrolytes after aerosolmtc). Expected: "
                        f"(SVB - BIN ions_t)/dtchem for sulfate and ammonium per section, (SVT - AIN gas)/dtchem for H2SO4 and NH3; MSA gas is zero. "
                        f"Sections with sodium or calcium salts (no ammonia co-uptake): {blocked or 'none'}; sections whose ammonium changed: {nh4_rows}. "
                        "rel 1e-9, absolute floor 1e-13 of the post-stage amount per dtchem (the taped change is a difference of two stored amounts)."),
        "parameter_overrides": over,
        "time_span": {"start": 0, "end": 0},
        "assertions": asr,
    })

t = DOC.read_text()
path = ["models", "Tests", "tests"]
existing = J.get(t, path)
idx = [i for i, x in enumerate(existing) if x["id"].startswith(PFX)]
for i in reversed(idx):
    t = J.list_del(t, path, i)
n = len(existing) - len(idx)
t = J.list_insert(t, path, n, tests)
json.loads(t)
DOC.write_text(t)
print(f"{len(tests)} non-volatile tape tests written ({sum(len(x['assertions']) for x in tests)} assertions)")
