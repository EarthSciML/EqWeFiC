# WRF-Chem single-column comparison of MOSAIC

Scripts that build, run and analyse the comparison of EqWeFiC's EqAtmChem single column with MOSAIC's aerosol as
state (`couplings/eqatmchem_scm_aerosol.esm`) against WRF-Chem, step by step over chemistry steps 364-413 of the
`chem_opt = 170` single-column run (CBM-Z gas chemistry with KPP, 8-section MOSAIC; WRF's `em_scm_xy` column,
Weisman-Klemp sounding, Kansas, 1997-06-20 12 UTC, 60 s chemistry step, 59 levels).

A case is run in one of two modes:

- **WRF-Chem rule** (validation): every MOSAIC procedure as WRF-Chem does it (ASTEM's sub-step from
  `ASTEM_calculate_dtmax`, its order of non-volatile and semi-volatile stages, the Kelvin loop, MESA's relaxation and
  the post-sub-step phase update, `move_sections` over the step's growth), so a step should reproduce WRF-Chem's.
- **Tolerance** (science): the same equations integrated to convergence (ASTEM sub-steps by step-doubling error
  control, the phase decided by the state, MESA solved by semismooth Newton), so the result does not depend on the
  sub-step lengths. WRF-Chem's ASTEM is not converged, so this mode is not expected to match WRF-Chem.

Everything here edits copies: a case is a directory holding copies of an EqWeFiC checkout's `components/`,
`couplings/` and `lib/`, with the case's defaults and edits, plus its run configs. No repository document is changed.

## Layout

| directory | contents |
|---|---|
| `build_case.sh` | builds a case of either mode from an EqWeFiC checkout, end to end (the order below) |
| `wrfchem_paths.py`, `config.example.json` | where the data, the WRF-Chem run, the cases and `run_plan` are (environment variables or a git-ignored `config.json`) |
| `case/` | the case builder (`make_aerosol_case.py` with `make_chem_case.py`, `set_case_mode.py`) and the case-only model edits of the multi-step comparison (stored-water diagnostics, `apply_secmove_finite.py`, `add_hysw_carry_diag.py`) |
| `run_configs/` | the seed run config (`seeds/mx_w.run.json`) and the scripts that turn it into the WRF-Chem-rule and tolerance configs |
| `model_edits/` | the scripts that wrote the model edits of EqWeFiC #61-#76 (and generated some of their tests). A case built from a checkout that carries those PRs does not need them; they apply the same edits to a case built from an older checkout |
| `multistep/` | the multi-step driver `msrun.py` (with `stepdata.py`, WRF-Chem's per-step forcing and state) and the run statistics (`metrics.py`, `stats.py`, `summary.py`, `compare_runs.py`, `section_errors.py`, ...) |
| `analysis/` | single-step comparisons, `compare_cases.py` (two cases, document by document), the free-run drift investigation (`drift/`) and the tolerance-convergence studies (`tolerance/`) |
| `jobs/` | example Slurm scripts: the WRF-Chem run, the integrator build, planning, multi-step runs |
| `obsolete/` | a script kept for the record only (see the end) |
| `design-history.md` | the working notes of December 2026 that explain the round 3-8 decisions |

## Dependencies

The scripts are plain Python 3 (numpy; netCDF4 for anything that reads the WRF-Chem history) and need nothing that
is not merged to be committed. To **run** them:

**EqWeFiC.** The model the cases are built from is EqWeFiC's MOSAIC stack, draft PRs #61-#76 (#61 is based on
main; the others are stacked on it). Branch `section-moving-remap` (#76) carries all of them; build cases from a
checkout of it until they are merged.

| PR | what | model-edit script (`model_edits/`) | run-config script (`run_configs/`) |
|---|---|---|---|
| #61 | MOSAIC's particle emissions into the aerosol state | `add_emissions.py` | (in the seed) |
| #62 | section moving as its own step after ASTEM | `add_secmove_step.py` | `mk_runcfg.py` (in the seed) |
| #64 | gas emissions as a coupling entry (emissions before vertmx) | `split_gas_emissions.py` | `mk_mix.py` (in the seed) |
| #65 | form_electrolytes after each ASTEM sub-step; solid-evaporation cap | `add_substep_form_electrolytes.py` | `add_form_elec_map.py` |
| #67 | WRF-Chem's Kelvin pass as map sources; the stored aerosol water | `add_kelvin_pass_water_diag.py` | `add_kelvin_pass_nodes.py` |
| #68 | ASTEM's H2SO4 and MSA condensation as its own component | `edit_model.py --part nonvol` (`make_nonvol.py`) | `add_nonvol_runcfg.py` |
| #69 | ASTEM's per-gas semi-implicit update (WRF-Chem-rule sub-step) | `edit_model.py --part pergas` | `add_nonvol_runcfg.py --part pergas` |
| #72 | restart of ASTEM's post-sub-step MESA update | `add_mesa_update_restart.py` | `mk_r4_restart.py` |
| #73 | WRF-Chem's own tests in the post-sub-step phase update | `add_update_phase_logic.py` | `mk_r5_update.py` |
| #74 | re-form each phase after a sub-step on mixed-route sections | `add_mixed_solid_reform.py` | `add_form_elec_map.py` (again) |
| #75 | sub-step phase from the state; MESA complementarity residual | `add_state_phase.py`, `add_mesa_complementarity.py` | `set_case_mode.py`, `tolerance_schedule.py` |
| #76 | section moving: WRF-Chem's finite remap over a whole step | `add_secmove_finite_step.py` | `case/apply_secmove_finite.py` |
| #80 | one sulfate-poor threshold, X_T >= 2, in every MOSAIC component in tolerance mode | the branch's components (`xt_poor`) | `set_case_mode.py` |

**EarthSciIntegrator.** `plan_one` and `run_plan` from a build that carries these open PRs (on top of main, which
has the grouped subcycles of D196, map nodes, `uses_increment` and leaf `bind_dt` the seed uses):

| PR | decision | needed by |
|---|---|---|
| #205 | D200: maps provide an algebraic operator's unknowns | `add_kelvin_pass_nodes.py --mode wrf` (the `kelvin` operator's `mapped`) |
| #203 | D201: one algebraic operator solved at several solve nodes | `mk_r3_wrf.py` (`mesa_entry`, `mesa_solve`, `mesa_phase`) |
| #204 | an operator's `bind_dt` applied at every leaf that runs it | `apply_secmove_finite.py` (`SecMoveStep.dt_step` bound on the `secmove` operator) |
| #210 | D207: maps set where an operator's next solve starts (`seeded`) | `mk_r4_restart.py` (`mesa` seeded `Mesa.e_salt`) |
| #211 | D208: a grouped subcycle's groups on threads, bit for bit | `run_plan --threads` (speed only; tolerance runs) |
| #212 | D209-D211: regime flags held per step-doubling trial, order-matched controller, estimated first step | `set_tolerance_mode.py` (`tolerance.hold`, ROS2) |
| #214 | D212: regime switches located in step-doubling subcycles | `set_tolerance_locate.py --locate` (the `t_l75_*` configs) |

The WRF-Chem-rule configs need #203, #204, #205 and #210; the tolerance configs also #211, #212 and #214.
`jobs/build_integrator.sh` builds both binaries. The planner also reads EarthSciDiscretizations' rules from
`ESD_ROOT` (the December 2026 runs used main at f233e91).

## Paths

`wrfchem_paths.py` resolves every path from an environment variable, else `config.json` in this directory (copy
`config.example.json`; git ignores it), else a default:

| key | variable | meaning |
|---|---|---|
| `data` | `EQWEFIC_DATA` | EqWeFiC's data directory (default `/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic` on the Illinois Campus Cluster): the instrumented WRF-Chem build and run inputs (`chem170_full/`), `chem170_full/replay_column.py`, the MOSAIC dumps, the WRF-Chem build image |
| `wrf_run` | `WRFCHEM_COLUMN_RUN` | the WRF-Chem run of `jobs/wrf_span.sh` (no default) |
| `cases` | `WRFCHEM_COLUMN_CASES` | where the cases are, for the analysis scripts that name a case (no default) |
| `runs` | `WRFCHEM_COLUMN_RUNS` | stand-alone run outputs of the drift and tolerance studies (default: `cases`) |
| `run_plan` | `RUN_PLAN` | EarthSciIntegrator's `run_plan` (no default) |
| `astem_tape` | `WRF_ASTEM_TAPE` | a WRF-Chem ASTEM tape, only for the test generators in `model_edits/` |

## 1. Inputs: the WRF-Chem run

`jobs/wrf_span.sh` reruns EqWeFiC's instrumented WRF-Chem (fork `ctessum-claude/WRF`, branch
`earthsciml-instrumented-chem170`, built in the data directory's `apptainer/wrf-chem-build.sif`; the saved
executables `chem170_full/bin/{ideal,wrf}.exe` and the run inputs `chem170_full/run/`) for 430 minutes with
`history_interval = 1` and the chemistry hooks dumping every call 358-422:

- `dumps/esm_dump_<process>_<call>.json` for `cbmz_kpp`, `chem_vertmx`, `wesely`, `emissions`, `wetdep_ls`,
  `mosaic` and `mosaic_drydep` (65 calls each, about 1.9 GB in all);
- `wrfout_d01_1997-06-20_12:00:00`, one frame per minute.

`multistep/stepdata.py` turns them into each step's forcing (`step_forcing(K)`: photolysis, emissions, the
meteorology of wrfout frame K, deposition and mixing inputs of call K-2, as EqWeFiC's `tools/fill_*_tests.py` map
them) and WRF-Chem's chemistry state at the start (the emissions dump's `chem_in`) and end (the `wetdep_ls` dump's
`chem_out`) of step K. It also reads EqWeFiC's `tools/esm_dump.py` and `tools/fill_emissions_tests.py` from this
checkout and `replay_column.py` from the data directory.

## 2. Building a case

```bash
export WRFCHEM_COLUMN_RUN=/path/to/wrfchem-column-run
validation/wrfchem-column/build_case.sh wrf-chem  <eqwefic checkout with #61-#76> <cases>/w364
validation/wrfchem-column/build_case.sh tolerance <eqwefic checkout with #61-#76> <cases>/t364
```

Each takes a few minutes (no solver runs). What it does, in order:

1. `case/make_aerosol_case.py <checkout> <case> --test eqatmchem_scm_aerosol_step364 --mode wrf-chem|tolerance`
   copies the checkout's documents (`make_chem_case.py`), writes the inline test's values as the coupled
   document's defaults, mounts the Kelvin unknown (`mosaic_kelvin_equilibrium.esm`) and MESA's
   (`mosaic_mesa_equilibrium.esm`), and sets the mode's switches (`set_case_mode.py`):

   | switch | wrf-chem | tolerance |
   |---|---|---|
   | `Rates.skip_evaporating_liquid` (ASTEM_flux_wet's signed equilibrium test, FORTRAN_BUGS B31) | 1 | 0 |
   | `Aerosol.substep_phase_held` (the maps after a sub-step read the phase held from its start) | 1 | 0 |
   | `Mesa.g` | `GasParticle.mesa_rate` (MOSAIC's relaxation) | `GasParticle.mesa_rate_cp` (complementarity residual) |
   | `xt_poor` of every MOSAIC component that has it (`Ps`, `Conform`, `FormElec*`, `I2E`, `Act`, `Eq`, `Tiny`, `Liq`, `Sol`, `Mix`): the sulfate ratio X_T from which a section is sulfate-poor | each component's default, MOSAIC's own literal (1.9999, > 2 or 2) | 2 in every component (`Aerosol.mode_xt_poor`) |

   `--start mosaic-entry` and `--start frame` start from MOSAIC's entry dump or a wrfout frame instead of the test
   (single-step checks against `analysis/compare_mosaic_step.py`, `compare_aerosol_frame.py`).
2. `multistep/msrun.py case <case>.base <case> 364`: WRF-Chem's chemistry start of step 364 and that step's forcing
   as the defaults (the driver replaces them at every step anyway).
3. Case-only diagnostics of the comparison, all on `couplings/eqatmchem_scm_aerosol.esm` and its neighbours:
   `add_water_out_diag.py` (the state `Aerosol.water_out` the run configs' maps write), `add_water_phase_diag.py`,
   `add_water_transfer_diag.py` (section moving and coagulation carry the stored water, as WRF-Chem carries its rsub
   water), `add_water_update_diag.py`. These four must run in this order.
4. Run configs, from the seed `run_configs/seeds/mx_w.run.json` (the WRF-Chem-rule multi-step config of
   2026-12-07: WRF-Chem's process order, emissions split before mixing, vertmx's theta 0.75 mixing, the ASTEM
   subcycle grouped by level with its sub-step from `ASTEM_calculate_dtmax`, section moving as its own leaf; it was
   written by hand from `couplings/eqatmchem_aerosol_mosaic_order_frzkg_tiny.run.json` and then `mk_runcfg.py` and
   `mk_mix.py wrf`). Each script edits the previous output; the order matters:

   | step | script | config written |
   |---|---|---|
   | a | `add_form_elec_map.py mx_w.run.json` | form_electrolytes map after the ASTEM leaf, `Rates.dt_sub` bound, `phase_jsolid` |
   | b | `add_nonvol_runcfg.py --part all --mode wrf mx_w.run.json` | the non-volatile leaf; ASTEM as WRF-Chem's per-gas update (ForwardEuler, `Rates.dt_semi` bound) |
   | c | `add_kelvin_pass_nodes.py --mode wrf mx_w.run.json` | Kelvin pass maps instead of the Kelvin solve; `water_diag` after the tiny seed |
   | d | `mk_r3_wrf.py mx_w.run.json mx_w_r3.run.json` | WRF-Chem's ASTEM order: entry Kelvin pass and MESA, non-volatiles once per step, conform, sub-steps ending with the MESA phase update |
   | e | `mk_r3_variants.py mx_w_r3.run.json mx_w_exact.run.json exact` | Kelvin pass and MESA once after `conform_nonvol`, MESA update warm-started |
   | f | `mk_r4_restart.py mx_w_exact.run.json mx_w_rsh.run.json rsh` | the MESA update's restart (`seeded`), the stored water after the update |
   | g | `add_form_elec_map.py mx_w_rsh.run.json` | again: step f rewrote `phase_jsolid`; this puts back its mixed-route maps (#74) |
   | h | `mk_r5_update.py mx_w_rsh.run.json mx_w_upd.run.json` | WRF-Chem's phase-update tests and the held branch |

   **WRF-Chem rule**, continuing from `mx_w_upd`:

   | step | script | |
   |---|---|---|
   | i | `case/add_drydep_stored_water.py <case>` | dry deposition reads the stored water at the step's start (model, case only) |
   | j | `mk_r7_growth.py mx_w_upd.run.json mx_w_r7.run.json` | section moving reads the growth over the whole ASTEM call, the non-volatile stage included. Must follow d: d moves the non-volatile stage out of the subcycle whose increment section moving read |
   | k | `case/apply_secmove_finite.py <case> <checkout> mx_w_r7.run.json mx_w_r8s.run.json` | section moving as WRF-Chem's finite `move_sections` (one ForwardEuler step, `SecMoveStep.dt_step` bound). With a checkout that has #76 it only checks the documents and rewrites the leaf; with an older one it copies #76's section-moving documents in |
   | l | `case/add_hysw_carry_diag.py <case> mx_w_r8s.run.json mx_w_r8.run.json` | our own stored hysteresis water, carried by section moving and coagulation and between steps (after `add_water_transfer_diag.py`) |

   `mx_w_r8.run.json` is the WRF-Chem-rule config; run it with `MSRUN_CARRY_WATER=1 MSRUN_CARRY_HYSW=1`.

   **Tolerance**, continuing from `mx_w_upd`:

   | step | script | |
   |---|---|---|
   | i | `wrf_to_tolerance.py mx_w_upd.run.json r6_tol.run.json --reltol 1e-4` | the ASTEM subcycle by step doubling (`tolerance`), with a 100 s ceiling instead of `ASTEM_calculate_dtmax` |
   | j | `set_astem_abstol.py r6_tol.run.json` | per-state absolute tolerances (gases 1 molecule cm-3, `Aerosol.r` 1e-20, `Aerosol.n` 1e-2) |
   | k | `set_tolerance_mode.py --drop NonVol.nh3_ok r6_tol.run.json` | ROS2 ASTEM leaf without freeze or the per-gas update; regime flags held per trial. `NonVol.nh3_ok` is dropped from the held flags because the non-volatile stage is its own leaf here, not in the ASTEM leaf |
   | l | `tolerance_schedule.py r6_tol.run.json t_newton.run.json --mesa newton` | no WRF-Chem phase bookkeeping (`phase_jsolid`, `mesa_restart`, `phase_update`, `phase_release`, `jhyst_store` dropped); every MESA solve by semismooth Newton to residual 1e-10 |
   | m | `set_tolerance_locate.py t_newton.run.json t_h75_N.run.json --reltol 1e-N` | the "held" configs at 1e-4, 1e-5, 1e-6 |
   | n | `set_tolerance_locate.py t_newton.run.json t_l75_N.run.json --reltol 1e-N --locate` | the "located" configs: switches located, `Rates.route_solid` held too |

   Other tolerance experiments: `tolerance_variants.py` (leaf algorithm, freeze, fixed sub-steps, MESA warm start
   and residual), `mk_mix.py ... retol` (tolerance-mode mixing: banded Rodas4, `Aerosol.vd_mixed` frozen).

In tolerance mode every state of the ASTEM leaf takes part in the step-doubling error control, diagnostic states
included: adding or removing a case-only diagnostic state changes the step sizes, so results then agree only to the
tolerance, not bit for bit (the working case `t75` had a hand-added mixed-route time diagnostic that no script makes).

A case's mode is in its model, not in its run configs: a run config of one mode planned on a case of the other mode
mixes the two. `python3 case/set_case_mode.py <case> wrf-chem|tolerance` switches a case (idempotent).

**A case from an older checkout.** The working cases of December 2026 were built from checkouts that had only part
of the stack and got the rest from `model_edits/` (each is idempotent and says which files it edits; see
`model_edits/README-kelvin-water.md` for #67). The cases' run configs are independent of that history.

## 3. Planning and running

```bash
# plan (about a minute and 2 GB for these configs); writes <case>/<plan dir>
PLAN_ONE=.../plan_one ESD_ROOT=.../EarthSciDiscretizations sbatch jobs/plan.sh <case> mx_w_r8.run.json plan_r8
# 50 steps, free and reset, WRF-Chem rule (about a minute a step)
RUN_PLAN=.../run_plan WRFCHEM_COLUMN_RUN=... ESD_ROOT=... WRFCHEM_COLUMN_HOME=$PWD/validation/wrfchem-column \
  sbatch jobs/ms.sh <case> plan_r8 364 50 free  free_r8  1 1
  sbatch jobs/ms.sh <case> plan_r8 364 25 reset reset_r8 1 1     # and 389 25 into the same outdir
# tolerance (about 5 minutes a step on 16 threads; a few steps)
  sbatch --cpus-per-task=16 jobs/ms.sh <case> plan_l75_5 364 3 reset reset_l75_5 0 0 16
```

`multistep/msrun.py run <case> <plan> <K0> <N> free|reset <outdir>` copies the plan per step, writes the step's
forcing and start state into the derived documents' defaults and runs `run_plan` over the 60 s step:

- **reset**: every step starts from WRF-Chem's chemistry start of that step, so each step's error is that step's
  alone;
- **free**: the first step starts from WRF-Chem's, each later one from our end state plus WRF-Chem's between-step
  (dynamics) increment, unclipped (a negative is passed on and counted in `negatives.json`); errors accumulate.

`MSRUN_CARRY_WATER=1` also carries the stored aerosol water (`Aerosol.water_out`), `MSRUN_CARRY_HYSW=1` the stored
hysteresis water (`Aerosol.hysw_out`), both needed by the `mx_w_r8` config. Each step keeps `end_<K>.npz` (the end
state in WRF-Chem's units); a job that stops resumes from the steps already written. `MSRUN_KEEP_JSON=1` keeps
`run_plan`'s full output.

## 4. Analysis

`multistep/metrics.py` defines every metric: a column error weighted by layer air mass, in units of the reference's
own gross change over the step (signed, and summed absolute per level), for the gases, the particles summed over the
sections, the gas-plus-particle totals, and the particles without the oscillating small sections.

| script | |
|---|---|
| `multistep/stats.py <case> <outdir> [wrf\|<outdir>]` | per-step and W-step-mean statistics of one run, with bootstrap intervals |
| `multistep/summary.py <case> <free> <reset> --levs 1 --steps 364,370,380,400,413` | the summary tables of a free and a reset run |
| `multistep/compare_runs.py <case> name=<outdir> ...` | several runs side by side |
| `multistep/section_errors.py <case> <outdir> ... --levs 8-17` | per-section errors (what section moving changes) |
| `multistep/compare.py <case> <outdir> ...` | per-step, per-level comparison with WRF-Chem |
| `multistep/neg_summary.py <outdir> ...` | negatives at the end of each step |
| `multistep/water_gap_npz.py <case> <outdir> <K> ...` | aerosol water per section against WRF-Chem's |
| `multistep/check_forcing.py <plan dir> [K]` | `stepdata.step_forcing` against a planned case's defaults (the forcing mapping's check) |
| `analysis/section34_share.py <case> <K> <outdir> ...` | sections 3 and 4 at levels 8-17 (the section-moving check of #76) |
| `analysis/compare_cases.py <case A> <case B>` | two cases document by document |
| `analysis/drift/` | the round 7 free-run drift study: `decomp.py`, `perlev.py`, `ts.py`, `lev1.py`, `colsec.py`, `colerr.py`, `lamcmp.py`, `l1cmp.py`, `na.py`, `vdep.py` (dry deposition velocity replayed from the dumps). They name the working cases and run directories of that study (under `WRFCHEM_COLUMN_CASES` and `WRFCHEM_COLUMN_RUNS`); `perlev.py` takes the case and run as arguments |
| `analysis/tolerance/` | tolerance convergence: `conv.py`, `conv_loc.py` (column differences between 1e-4, 1e-5, 1e-6 runs over WRF-Chem's one-step change), `order.py`, `endcmp.py`, `flags.py` (the regime flags a planned ASTEM document has, for `set_tolerance_mode.py --hold-from`) |

## Checking a rebuild

`analysis/compare_cases.py <new case> <old case> --ignore-descriptions --ignore-keys tests metadata` compares
every document of two cases as JSON. The run configs a build writes are reproduced exactly (as JSON) by the scripts
above from the seed; the model documents differ from a working case only by the checkout the case was built from.

## Not here

- Data and outputs: the WRF-Chem run, the cases, plans and run outputs stay on the cluster.
- `obsolete/make_kelvin_pass_model.py`: the second model file of the WRF-Chem-rule Kelvin pass, replaced by
  EarthSciIntegrator #205's mapped unknowns (kept for the record; nothing uses it).
- Single-column weather and gas-chemistry case scripts of the same working directory (`make_scm_case.py`,
  `chem_frame_case.py`, `compare_scm.py`, `compare_chem_step.py`), which are not part of the MOSAIC comparison.
