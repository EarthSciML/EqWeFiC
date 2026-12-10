# Kelvin one-pass map and stored-water diagnostic: applying them to a case

EqWeFiC branch `kelvin-onepass-water-diag` (#67), stacked on
`substep-form-electrolytes` (#65). All scripts are idempotent.

## Order, on a fresh copy of cases/ms364g (after the other agents' model edits)

```bash
S=validation/wrfchem-column   # this directory
CASE=<new case>
# 1. model edits (phase state, phase parameters, Aerosol variables and couplings) -- same edits as the branch
python3 $S/model_edits/add_kelvin_pass_water_diag.py $CASE
# 2. (removed 2026-12-08: no second model file; with EarthSciIntegrator D200 the WRF-rule config maps Kelvin.aw.
#    make_kelvin_pass_model.py is kept only in obsolete/.)
# 3. run configs (in place)
cd $CASE/couplings
python3 $S/run_configs/add_kelvin_pass_nodes.py --mode wrf mx_w.run.json             # WRF-rule configs
python3 $S/run_configs/add_kelvin_pass_nodes.py --mode tol mx_tol1e-4_w.run.json mx_tol1e-5_w.run.json   # tolerance configs
```

Then plan as usual (jobs/plan.sh). The case must already hold the multi-step diagnostic state
`Aerosol.water_out` (ms364g does).

## What the run-config script does

WRF-rule mode (`--mode wrf`):
- the main model file; the operator `kelvin` gets `"mapped": ["Kelvin.aw"]` (EarthSciIntegrator D200, PR #205);
- map operators `kelvin_start` = `{"Kelvin.aw": "Ps.aw_start"}` and `kelvin_pass` = `{"Kelvin.aw": "Ps.aw_pass"}`;
- in `astem_substeps`, the solve node `kelvin_solve` replaced by
  `{"id": "kelvin_start", "map": "kelvin_start"}` then `{"id": "kelvin_pass_01" ... "kelvin_pass_10", "map": "kelvin_pass"}`
  (WRF's at most ten updates; a pass after the loop has stopped changes nothing), before `mesa_solve`;
- `water_diag` = `{"Aerosol.water_out": "Aerosol.water_rsub_zsr"}`, node `{"id": "water_out", "map": "water_diag"}`
  moved from the end of the step to right after `tiny_seed` inside `astem_substeps`.

Resulting subcycle sequence (snippet):

```json
{"id": "kelvin_start", "map": "kelvin_start"},
{"id": "kelvin_pass_01", "map": "kelvin_pass"}, ... {"id": "kelvin_pass_10", "map": "kelvin_pass"},
{"id": "mesa_solve", "solve": "mesa", ...unchanged...},
{"id": "tiny_seed", "map": "tiny"},
{"id": "water_out", "map": "water_diag"},
{"leaf": "astem", ...unchanged...}
```

Tolerance mode (`--mode tol`): Kelvin solve kept; `water_diag` source changed to `Aerosol.water_rsub_zsr`, node
`water_out` at the end of the step.

## Why there is no longer a model variant

Before EarthSciIntegrator D200 (draft PR EarthSciML/EarthSciIntegrator#205) a map could not write a solved
algebraic unknown, so the WRF-rule runs used a second model file without the Kelvin unknown, fed from a
no-tendency state Aerosol.aw_kel. With D200 the kelvin operator lists Kelvin.aw in `"mapped"` and the maps write
it directly; the second model file and Aerosol.aw_kel were removed (EqWeFiC #67 commit 652acf5, 2026-12-08).
Needs an EarthSciIntegrator build with #205.

For WRF-Chem's exact ASTEM order (entry solves, non-volatile stage once per step, phase update after every
sub-step; D201) see run_configs/mk_r3_wrf.py, applied after these scripts.

## Checks done (2026-12-08, working case ms364k = ms364g + these scripts)

- Both configs plan (plan_kp_w, plan_kp_tol1e-4_w); the WRF-rule one runs (step 364 defaults, 195 s).
- Comparison scripts of that check (aw_cmp.py, water_gap.py) are not kept; multistep/water_gap_npz.py does the
  same water comparison on multi-step outputs.
- WRF-rule results (one step from WRF's start, steps 364/380/409): bin water activity vs WRF median 2e-6 to 3e-6
  (Newton root: 8.8e-4); column water vs WRF +0.79%/+0.77%/+0.69% (before, ungated Zsr water: +2.3%/+2.2%/+2.0%).
  Step ~280 s vs ~205 s before.
- Tolerance-mode runs NOT verified: both one-step runs of kp_tol1e-4_w (slurm 13065228, step 364; 13065433,
  step 409) were cancelled at the 4 h limit without finishing. The tolerance edit only changes the water map
  source and moves its node to the step end; no baseline runtime of the unmodified mx_tol1e-4_w from the same
  start exists, so whether 4 h is normal or a slowdown is not known. Next: run both side by side on the
  ctessum partition, then `python3 diag/water_kp/water_gap.py 409 <out json>`.
