# Single-column WRF-Chem chemistry: CBM-Z and MOSAIC

Run WRF-Chem's `chem_opt = 170` chemistry (CBM-Z gas chemistry through KPP and the 8-section MOSAIC aerosol) on
WRF's idealized `em_scm_xy` column, and EqWeFiC's EqAtmChem column with MOSAIC's aerosol as state
(`couplings/eqatmchem_scm_aerosol.esm`) over the same 430 chemistry steps of 60 s, then compare them. The column is
the Weisman–Klemp sounding over Kansas (37.6 N, 96.7 W) with 59 levels to 20 km, from 1997-06-20 12 UTC (about 05:30 local
solar time, under an hour after sunrise) to 19:10 UTC (about 12:40 solar time), with synthetic hourly anthropogenic emissions and Gunther biogenic emissions.

WRF-Chem runs the whole model: dynamics, physics and chemistry. EqWeFiC runs the chemistry: emissions, vertical
mixing and dry deposition, gas chemistry, and MOSAIC's aerosol processes, in WRF-Chem's order. Each step takes
WRF-Chem's meteorology, photolysis rates, emission rates and deposition inputs of that step. Two kinds of run:

- **Free runs.** Our chemistry state is carried from step to step. The first step starts from WRF-Chem's initial
  state; each later step starts from our end state plus WRF-Chem's change between its steps (what its dynamics did
  to the chemistry), so our errors accumulate over the 430 steps.
- **Reset runs.** Every step starts from WRF-Chem's state at that step, so each step's error is its own.

Each kind runs in two modes (see `validation/wrfchem-column/README.md`):

- **WRF-Chem rule** (validation): every MOSAIC procedure as WRF-Chem does it, so a step should reproduce WRF-Chem's.
- **Tolerance** (science): the same equations integrated to convergence (relative tolerance 1e-5). WRF-Chem's own
  MOSAIC step is not converged, so this mode is not expected to match WRF-Chem.
