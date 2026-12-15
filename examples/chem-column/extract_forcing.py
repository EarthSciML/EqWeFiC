#!/usr/bin/env python3
"""Keep what the multi-step drivers read from WRF-Chem's per-call dumps, in one compressed file.

  extract_forcing.py <dumps dir> <registry.chem> <wrfout> <steps> <out.npz>

The instrumented WRF-Chem writes every input and output of each chemistry process call as JSON
(esm_dump_<process>_<call>.json, about 28 MB a step, mostly MOSAIC's internal state). The drivers in
validation/wrfchem-column/multistep (stepdata.py) read only a few of those variables: the photolysis rates and
density (cbmz_kpp), the emission rates, column geometry and chemistry state at the step's start (emissions), the
rain rate and chemistry state at the step's end (wetdep_ls), the dry-deposition inputs (wesely, chem_vertmx,
mosaic_drydep) and MOSAIC's entry state (mosaic, for the hysteresis water). This writes exactly those, keyed
"<process>|<call>|<variable>", plus the chem_opt = 170 species names of the WRF source's registry, to <out.npz>,
which stepdata.py reads in place of the dumps when WRFCHEM_COLUMN_FORCING names it.

Calls are counted per process. emissions, cbmz_kpp, mosaic and wetdep_ls run at every step, so call K is step K.
WRF-Chem calls dry_dep_driver (vertical mixing and dry deposition) only from step 3 (chem_driver.F: ktau > 2), so
wesely, chem_vertmx and mosaic_drydep call K is step K + 2. Every kept call's own ktau is checked (cbmz_kpp has none), and WRF-Chem's
end state of each step (wetdep_ls chem_out) is checked to equal the history frame of that minute.
"""
import sys
from pathlib import Path

import netCDF4
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
from esm_dump import load  # noqa: E402

KEEP = {
    "cbmz_kpp": ["jv", "rho_phy"],  # carries no ktau: its call count is the step
    "emissions": ["ktau", "emis_ant", "alt", "gsw", "chem_in", "rho", "dz8w"],
    "wetdep_ls": ["ktau", "rain", "chem_out"],
    "mosaic": ["ktau", "ltot2", "rsub_in", "massptr_aer", "numptr_aer", "hyswptr_aer", "waterptr_aer"],
    "wesely": ["ktau", "ta", "ustar", "rmol", "zntt"],
    "chem_vertmx": ["ktau", "ekmfull"],
    "mosaic_drydep": ["ktau", "aer_res"],
}
DRYDEP = ("wesely", "chem_vertmx", "mosaic_drydep")
FIRST_DRYDEP_STEP = 3


def chem_names(registry):
    for line in open(registry):
        if line.startswith("package") and "chem_opt==170" in line:
            return line.split()[-1].split(":", 1)[1].split(",")
    raise SystemExit(f"{registry}: no chem_opt==170 package")


def main():
    dumps, registry, wrfout, steps, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
    names = chem_names(registry)
    hist = netCDF4.Dataset(wrfout)
    nframes = len(hist.dimensions["Time"])
    if nframes < steps + 1:
        raise SystemExit(f"{wrfout} has {nframes} frames, fewer than {steps + 1}")
    arrays = {"chem_names": np.array(names)}
    worst = 0.0
    for K in range(1, steps + 1):
        for proc, keep in KEEP.items():
            call = K - (FIRST_DRYDEP_STEP - 1) if proc in DRYDEP else K
            if call < 1:
                continue
            v = load(f"{dumps}/esm_dump_{proc}_{call}.json")["vars"]
            if "ktau" in keep and int(v["ktau"]) != K:
                raise SystemExit(f"{proc} call {call} is step {v['ktau']}, not {K}")
            for name in keep:
                arrays[f"{proc}|{call}|{name}"] = np.asarray(v[name])
        # WRF-Chem's end state of step K is the history frame of minute K.
        co = arrays[f"wetdep_ls|{K}|chem_out"]
        for i, c in enumerate(names):
            f = np.asarray(hist.variables[c][K, :, 0, 0], dtype=float)
            d = np.max(np.abs(co[:, i + 1] - f))
            worst = max(worst, d / max(np.max(np.abs(f)), 1e-300))
        if K % 50 == 0:
            print(f"step {K}", flush=True)
    if worst > 0:
        raise SystemExit(f"wetdep_ls chem_out differs from the history by {worst:.3e} (relative)")
    np.savez_compressed(out, **arrays)
    print(f"{out}: {len(arrays)} arrays for steps 1-{steps}; end states equal the history frames")


if __name__ == "__main__":
    main()
