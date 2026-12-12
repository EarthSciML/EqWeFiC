# Free-run errors in WRF-Chem-rule mode are amplification, not process differences

Column: EqWeFiC MOSAIC single column against WRF-Chem chem_opt 170, steps 364–413.
Case: ms364r8h; ms364r9w and ms364r9 behave the same way.

## The two run kinds

- **Reset run:** every step starts from WRF-Chem's own start of chemistry. It measures the step map: our chemistry
  step against WRF-Chem's on identical input.
- **Free run:** every step starts from our previous end plus WRF-Chem's between-step increment (transport, emissions
  and the other non-chemistry processes). Any start error is carried forward and passed through the step map again.

Errors are in units of G, WRF-Chem's column change over the step, as defined in `multistep/metrics.py`. The "mid-level small
sections" are sections 1–4 at levels 8–17.

**Decision:** WRF-Chem-rule free runs are judged by the reset runs plus the gas-plus-particle totals (TNH = NH3 + NH4,
TNO3 = HNO3 + NO3, TCl = HCl + Cl). The free-run gas/particle split is not used as an acceptance metric. The evidence
is below.

## 1. Ammonium: rectification at the neutralization limit

- **Where it sits.** The free run's signed ammonium error is −0.24 G per step [95% interval −0.36, −0.11]. All of it
  is in the mid-level small sections: −0.241 there, +0.006 everywhere else. Ammonia mirrors it (+0.27), and the
  gas-plus-particle total TNH is matched to 2.5e-5 G. Ammonia is moved between gas and particle, not lost.
- **The reset run has no matching bias.** In the same region it gives +0.002 [−0.003, +0.008].
- **The step map flips start errors.** It reverses the sign of a start error, with gains of about −0.5 to −2, so the
  free run oscillates around WRF-Chem. The carried part of the end error (amplification) is
  −0.06 [−0.13, +0.03] G per step.
- **Perturbation test** (`lam.py`, `lamresp.py`). One step starts from WRF start + λ × (free start − WRF start), at
  λ = ±0.5 and ±1, for 8 steps. The response is strongly nonlinear. Its even part (the same sign for +λ and −λ)
  reaches ±0.5 G at single steps.
- **Neutralization analysis** (`neut.py`). The neutralization ratio is NH4 / (2 SO4 + NO3 + Cl).
  - Where WRF-Chem sits at the cap (ratio ≥ 0.995), the free run is short by −0.20 G per step.
  - Where the free run sits at the cap, the error is +0.09.
  - About 12% of cells sit at the cap in WRF-Chem, the free run and the reset run alike.

  So the free state reaches and leaves the cap at different cells from WRF-Chem. A cell that is capped cannot hold
  more ammonium, so start errors of either sign lower ammonium there. This turns the oscillation into a negative mean.
- **Swap test** (`attrib.py`, `attrib_an.py`). One step starts from WRF-Chem's start with one group of quantities
  taken from the free start, at steps 376, 378 and 380.
  - Swapping only the small-section aerosol reproduces the ammonium error: −1.03 of −1.31 G, −0.28 of −0.31, and
    −0.18 of −0.17.
  - Swapping the gases, section 6, sections 5/7/8, the stored and hysteresis water, or carbonate gives about zero.
- **Spread between runs.** Across 9 free runs with different, unrelated changes, the signed ammonium error ranges from
  −0.04 to −0.24. That spread is the run-to-run noise.

## 2. Nitrate: the section-6 event at levels 15–17

- **What happens.** The free run's nitrate excluding the small sections (NO3x) has a signed error of +0.88 G. It comes
  from coarse section 6 at levels 15–17, which takes up nitrate faster than WRF-Chem during steps 373–388. The excess
  peaks at +100% of WRF-Chem's section-6 nitrate and decays to +8% by step 412.
- **Total nitrate is unaffected.** Gas-plus-particle nitrate stays within 0.01% throughout.
- **The step map is right.** In the reset run, section-6 nitrate there is within about 0.1% at every step.
- **Swap test.** Swapping only section 6's start reproduces the free step exactly: +53 vs +50, +842 vs +838 and
  +750 vs +767, in units of 1e-15 mol/mol. Swapping the gases, the small sections, sections 5/7/8, the water or
  carbonate leaves the reset answer unchanged.
- **Cause.** A slightly drifted section-6 composition at level 17 (nitrate +4%, chloride +10%, ammonium +9%,
  water −18% at step 376) is enough to move section 6 onto a different uptake path. The event appears in every free
  run (r6, r7w, r8h, g, r9w), so no single change causes it.

## Scripts

Paths are relative to `validation/wrfchem-column/`.

| script | purpose |
|---|---|
| `multistep/lam.py` | perturbation steps |
| `multistep/attrib.py` | one-group swap steps |
| `analysis/free_run/lamresp.py` | odd and even parts of the perturbation response |
| `analysis/free_run/attrib_an.py` | swap-test table |
| `analysis/free_run/decomp_ms.py` | splits the end error into the reset error and the carried start error |
| `analysis/free_run/neut.py` | neutralization-ratio analysis |
| `analysis/free_run/nh4map.py`, `nh4ts.py` | level-by-section maps and time series |
