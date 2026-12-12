#!/usr/bin/env python3
"""WRF-Chem's own KPP CBM-Z step, replayed in the Fortran (cbmz_driver, WRF's generated KPP code, real64) from the
dumped KPP input of each step, with WRF's settings and with tighter ones.

  kppref.py <K0> <K1> <variant>...      variants: wrf | tight | cont   -> <runs>/kppref/<variant>_<K>.npy (or $KPPREF_DIR)
  wrf   : WRF's own settings (rtol = real32 1e-3, atol 1 molec/cm3, Rodas3, Hstart 0.6) -- must equal var_out
  tight : rtol 1e-10, atol 1e-6 (the converged solution of WRF's step: rate coefficients updated once per step)
  cont  : as tight, the step in 600 sub-steps with RCONST updated before each (the ten peroxy-dependent
          coefficients follow the state: the continuous mechanism's converged solution)
"""
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import stepdata  # noqa: E402,F401  (puts EqWeFiC's tools on the path)
import esm_dump  # noqa: E402
import wrfchem_paths as P  # noqa: E402

D = P.dumps()
OUT = os.environ.get("KPPREF_DIR") or P.runs("kppref")
DRV = f"{P.data()}/wrf-chem170/kernels/build/cbmz_driver"   # the instrumented build's KPP replay
VAR = {"wrf": (None, None, 1), "tight": (1e-10, 1e-6, 1), "cont": (1e-10, 1e-6, 600)}


def run(K, var):
    rtol, atol, nsub = VAR[var]
    d = esm_dump.load(f"{D}/esm_dump_cbmz_kpp_{K}.json")
    v = d["vars"]
    if rtol is not None:
        v["rtol"] = np.full(np.asarray(v["rtol"]).shape, rtol)
        v["atol"] = np.full(np.asarray(v["atol"]).shape, atol)
    flat = f"{OUT}/in_{var}_{K}.flat"
    esm_dump.to_flat(d, flat)
    env = dict(os.environ, ESM_NSUB=str(nsub))
    subprocess.run([DRV, flat, f"{OUT}/r_{var}_{K}.json"], check=True, env=env)
    r = esm_dump.load(f"{OUT}/r_{var}_{K}.json")["vars"]
    y = np.asarray(r["var_out_replay"], float)
    np.save(f"{OUT}/{var}_{K}.npy", y)
    os.remove(flat); os.remove(f"{OUT}/r_{var}_{K}.json")
    if var == "wrf":
        assert np.array_equal(y, np.asarray(v["var_out"], float)), K
    return y


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    k0, k1 = int(sys.argv[1]), int(sys.argv[2])
    for K in range(k0, k1 + 1):
        for var in sys.argv[3:]:
            run(K, var)
        print(K, flush=True)
