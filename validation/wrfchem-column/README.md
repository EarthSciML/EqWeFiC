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
| `case/` | the case builder (`make_aerosol_case.py` with `make_chem_case.py`, `set_case_mode.py`) and the case-only model edits of the multi-step comparison (stored-water diagnostics, `apply_secmove_finite.py`, `add_water_mixing.py`, `apply_secmove_gasclip.py`, `apply_mix_fidelity_case.py`; the diagnostic `add_stage_snapshots.py`) |
| `run_configs/` | the seed run config (`seeds/mx_w.run.json`) and the scripts that turn it into the WRF-Chem-rule and tolerance configs |
| `model_edits/` | the scripts that wrote the model edits of EqWeFiC #61-#76 and #81 (and generated some of their tests). A case built from a checkout that carries those PRs does not need them; they apply the same edits to a case built from an older checkout |
| `multistep/` | the multi-step driver `msrun.py` (with `stepdata.py`, WRF-Chem's per-step forcing and state), the run statistics (`metrics.py`, `stats.py`, `summary.py`, `compare_runs.py`, `section_errors.py`, ...) and the perturbed single steps of the free-run study (`lam.py`, `attrib.py`) |
| `analysis/` | single-step comparisons, `compare_cases.py` (two cases, document by document), the free-run drift investigation (`drift/`), the free-run ammonium study (`free_run/`, see `free-run-noise.md`), the reset-run bias study (`reset_bias/`) and the tolerance-convergence studies (`tolerance/`) |
| `jobs/` | example Slurm scripts: the WRF-Chem run, the integrator build, planning, multi-step runs |
| `obsolete/` | a script kept for the record only (see the end) |
| `design-history.md` | the working notes of December 2026 that explain the round 3-8 decisions |
| `free-run-noise.md` | why WRF-Chem-rule free runs are judged by the reset runs and the gas-plus-particle totals (round 9) |

## Dependencies

The scripts are plain Python 3 (numpy; netCDF4 for anything that reads the WRF-Chem history). To **run** them, build
cases from EqWeFiC main and use `plan_one` and `run_plan` from EarthSciIntegrator main: every PR listed below is merged
(EqWeFiC main f45b014 and EarthSciIntegrator main 5bfebe60 were checked on 2026-12-12: a WRF-Chem-rule case rebuilt with
`build_case.sh` reproduces the reset runs of the working case bit for bit). The tables say which PR brought each
feature and which script uses it.

**EqWeFiC.** The model the cases are built from is EqWeFiC's MOSAIC stack, PRs #61-#76 and #78-#83, all on main.
#80 changes only tolerance mode (`set_case_mode.py tolerance` binds its threshold); WRF-Chem-rule cases keep each
component's default.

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
| #78 | section moving clips the sixteen host gases at 0 on entry, as `move_sections_initial_conform` does | `case/apply_secmove_gasclip.py` (copies from a checkout of #78) | none (the `secmove` operator already selects the new terms) |
| #81 | WRF-Chem-rule mixing fidelity: conform's carbonate written back; `dry_dep_driver`'s `epsilc` floor on the mixed values (`r_mixfloor`, `n_mixfloor`, `CBMZColumn.<G>_mixfloor`, switch `mix_floor`) | `model_edits/apply_mix_fidelity.py` | `case/apply_mix_fidelity_case.py` |
| #82 | ASTEM's mass-transfer coefficients from the wet diameter at the ASTEM call's entry (`dp_wet_call`, switch `mtc_per_call`), as WRF-Chem calls `aerosolmtc` once per call | `model_edits/apply_mtc_per_call.py` | `run_configs/add_mtc_hold.py`; `set_case_mode.py` sets `mtc_per_call` |
| #83 | CBM-Z's ten peroxy-dependent rate coefficients from the peroxy radicals at the gas-chemistry call's entry (`CBMZColumn.<X>_call`, switch `peroxy_per_call`), as WRF-Chem calls `Update_RCONST` once per chemistry step | none (the PR's documents) | `run_configs/add_peroxy_hold.py`; `set_case_mode.py` sets `peroxy_per_call` |
| #80 | one sulfate-poor threshold, X_T >= 2, in every MOSAIC component in tolerance mode | none (the PR's components, `xt_poor`) | `set_case_mode.py` |
| #130 | MESA's solid salts as fractions of the most a section can form, in the tolerance mode (`couplings/mosaic_mesa_salt_fraction.esm`, `Eq.x_salt`) | none (the documents) | `set_case_mode.py`, `tolerance_schedule.py` |
| #116 | the number fitted to each section's dry volume (`Aerosol.n_fitted`); coagulation's dry mass, volume and density from the state in place of one step's recorded values | none (the PR's documents) | `run_configs/add_number_fit.py` |

**EarthSciIntegrator.** `plan_one` and `run_plan` from main, which has the grouped subcycles of D196, map nodes,
`uses_increment` and leaf `bind_dt` the seed uses, and these merged PRs:

| PR | decision | needed by |
|---|---|---|
| #205 | D200: maps provide an algebraic operator's unknowns | `add_kelvin_pass_nodes.py --mode wrf` (the `kelvin` operator's `mapped`) |
| #203 | D201: one algebraic operator solved at several solve nodes | `mk_r3_wrf.py` (`mesa_entry`, `mesa_solve`, `mesa_phase`) |
| #204 | an operator's `bind_dt` applied at every leaf that runs it | `apply_secmove_finite.py` (`SecMoveStep.dt_step` bound on the `secmove` operator) |
| #210 | D207: maps set where an operator's next solve starts (`seeded`) | `mk_r4_restart.py` (`mesa` seeded `Mesa.e_salt`) |
| #211 | D208: a grouped subcycle's groups on threads, bit for bit | `run_plan --threads` (speed only; tolerance runs) |
| #212 | D209-D211: regime flags held per step-doubling trial, order-matched controller, estimated first step | `set_tolerance_mode.py` (`tolerance.hold`, ROS2) |
| #214 | D212: regime switches located in step-doubling subcycles | `set_tolerance_locate.py --locate` (the `t_l75_*` configs) |
| #215 | D213: a run's pure-output states (diagnostics nothing reads) left out of error control | tolerance runs of cases with case-only diagnostic states (see the end of section 2) |
| #218 | D216-D218: faster tolerance-mode runs, bit for bit; `run_plan --serve` (one resident process, the plan loaded once) | `MSRUN_SERVE=1` (`multistep/msrun.py`, section 3) |
| #219 | D219: `tolerance.reuse_jacobian`, a Rosenbrock (ROS2 only) leaf's Jacobian reused in a step-doubling trial | `set_tolerance_mode.py` (writes `reuse_jacobian: "trial"`, D273) |
| #222 | D221: a `relax` solve's `last_pass`, states set after the solve from observeds at the iterate each section's last pass started from | `add_mesa_lag_water.py` (`mesa_phase`'s `last_pass`, on the solve node that #203 and #210 set up) |
| #221 | D220: `newton.chord`, a solve's Newton iteration keeping its last formed Jacobian while each full step at least halves the residual | `tolerance_schedule.py --mesa newton` (writes `newton.chord: true` on every MESA solve node) |
| #223 | D222: `controller: "KPP"`, KPP's own step-size rule restarted every invocation | `run_configs/set_gaschem_kpp.py` (`mx_w_r15`, step t) |
| #250 | D235: `newton.shift`, a diagonal shift of a solve's Newton system tied to the residual (finite steps where the Newton matrix is singular) | `tolerance_schedule.py --mesa newton` on a case with MESA's shared-ion limits (writes `newton.shift: 1`) |

The WRF-Chem-rule configs use #203, #204, #205, #210, #222 and #223; the tolerance configs also #211, #212, #214,
#215, #219 and #221, and with MESA's shared-ion limits #250. `MSRUN_SERVE=1` uses #218. The December 2026 working runs were made with integration builds
that carried these PRs before they were merged (for #222, the reference branch `relax-last-pass-on-seeded`, its
change on #210's stack).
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
validation/wrfchem-column/build_case.sh wrf-chem  <eqwefic checkout> <cases>/w364
validation/wrfchem-column/build_case.sh tolerance <eqwefic checkout> <cases>/t364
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
   | MESA's unknown, the document mounted as `Mesa` | `mosaic_mesa_equilibrium.esm`: the solid amounts `e_salt`, in which `mesa_ptc` steps | `mosaic_mesa_salt_fraction.esm`: their fractions `x_salt` of the most the section can form (`Mesa.x_salt` coupled to `Eq.x_salt`) |
   | `Aerosol.mtc_per_call` (ASTEM's kg from the wet diameter at the call's entry, held by the run config's `mtc_hold` map) | 1 | 0 |
   | `xt_poor` of every MOSAIC component that has it (`Ps`, `Conform`, `FormElec*`, `I2E`, `Act`, `Eq`, `Tiny`, `Liq`, `Sol`, `Mix`): the sulfate ratio X_T from which a section is sulfate-poor | each component's default, MOSAIC's own literal (1.9999, > 2 or 2) | 2 in every component (`Aerosol.mode_xt_poor`) |

   The fraction lets the tolerance mode's solve take derivatives at any total. In amounts, the share of a species left in
   the liquid changes by nu / total per unit of solid, which overflows where transport has left a species (calcium, on
   CONUS columns) at a vanishing total. The WRF-Chem-rule relaxation takes no derivative and keeps WRF-Chem's amounts.

   `--start mosaic-entry` and `--start frame` start from MOSAIC's entry dump or a wrfout frame instead of the test
   (single-step checks against `analysis/compare_mosaic_step.py`, `compare_aerosol_frame.py`).
2. `multistep/msrun.py case <case>.base <case> 364`: WRF-Chem's chemistry start of step 364 and that step's forcing
   as the defaults (the driver replaces them at every step anyway).
3. Case-only diagnostics of the comparison, all on `couplings/eqatmchem_scm_aerosol.esm` and its neighbours:
   `add_water_out_diag.py` (the state `Aerosol.water_out` the run configs' maps write), `add_water_phase_diag.py`,
   `add_water_transfer_diag.py` (section moving and coagulation carry the stored water, as WRF-Chem carries its rsub
   water), `add_water_update_diag.py`, `add_water_nuc_diag.py` (nucleation adds water to the stored water, as
   `mosaic_newnuc_1clm` does). These five must run in this order.
4. Run configs, from the seed `run_configs/seeds/mx_w.run.json` (the WRF-Chem-rule multi-step config of
   2026-12-07: WRF-Chem's process order, emissions split before mixing, vertmx's theta 0.75 mixing, the ASTEM
   subcycle grouped by level with its sub-step from `ASTEM_calculate_dtmax`, section moving as its own leaf; it was
   written by hand from `couplings/eqatmchem_aerosol_mosaic_order_frzkg_tiny.run.json` and then `mk_runcfg.py` and
   `mk_mix.py wrf`). The seed solves the particle-mixing leaf and the implicit section-moving leaf of the tolerance
   configs with `banded` (one band solve per column), not `dense_lu` over the whole column, which spec/run-config.md
   keeps for toy problems (2026-12-10: a WRF-Chem-rule reset step 364 is bit for bit the same). Section moving reads
   the column's geometry (the host-gas clip of #78), so its operator is column-local and EarthSciIntegrator refuses
   `block_lu` for it, which needs a pointwise operator. With `banded`, a tolerance step at 1e-5 takes 160-195 s on 16
   threads against about 256 s with `dense_lu`, and the results agree to 1.2e-7 of WRF-Chem's one-step change
   (2026-12-12). In WRF-Chem-rule mode section moving is one ForwardEuler step and has no linear solve. Each script
   edits the previous output; the order matters:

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
   | l | `run_configs/add_hysw_store.py mx_w_r8s.run.json mx_w_r8.run.json` | the map `hysw_store` (`Aerosol.hysw` <- `Aerosol.hysw_end`) right after the ASTEM call: the hysteresis water stored at the end of the gas-particle exchange. The state, what is stored and how the particles carry it are the model's, in both modes |
   | m | `case/add_water_mixing.py <case>` | the stored water mixed with the other particle quantities (WRF-Chem's vertmx mixes every chem species, `water_a0b` included; the model mixes the hysteresis water itself) (model, case only; the run config is unchanged, the working case's copy is `mx_w_r9w`) |
   | n | `case/apply_secmove_gasclip.py <case> <checkout with #78>` | section moving clips the host gases at 0 on entry (#78; with a checkout that has #78 it only checks the documents). No run-config change (`mx_w_r9`); in the 50-step column it changes nothing bit for bit, because no host gas reaches section moving negative |
   | o | `case/apply_mix_fidelity_case.py <case> mx_w_r8.run.json mx_w_r10.run.json` | #81's edits (idempotent), the same `epsilc` floor on the case-only stored water and on the hysteresis water, `mix_floor` = 1; the run config gets the map `mix_floor` before gas mixing and after particle mixing (`dry_dep_driver`'s `pblst = max(epsilc, chem)` and `chem = max(epsilc, pblst)`), and the particle mixing leaf freezes `Aerosol.vd_mixed` (`dry_dep_driver` computes the deposition velocity once, before vertmx). Needs m first |
   | p | `run_configs/add_mtc_hold.py mx_w_r10.run.json mx_w_r11.run.json` | the map `mtc_hold` (`Aerosol.dp_wet_call` <- `Aerosol.dp_wet`) right after the entry MESA solve, where WRF-Chem's ASTEM calls `aerosolmtc`; with `mtc_per_call` = 1 (`set_case_mode.py`, #82) the non-volatile stage and every sub-step use those kg. For a case from a checkout without #82, run `model_edits/apply_mtc_per_call.py <case>/couplings` and `case/set_case_mode.py <case> wrf-chem` first |
   | q | `run_configs/add_mesa_lag_water.py <case> mx_w_r11.run.json mx_w_r13.run.json` | the stored water after a sub-step's MESA update formed at the salts of MESA's last evaluation, as `mesa_ptc` leaves `water_a`: formed at the start of each pass, before small salts dissolve, so one salt update behind the salts it returns when it stops at `nmax_mesa` = 80. `mesa_phase` gets `"last_pass": {"Aerosol.water_out": "Aerosol.water_out_update"}` (EarthSciIntegrator #222, D221) in place of the map `water_phase`. The map `water_solid` (0 where the section ends all solid) runs once, after the last sub-step: within the sub-steps only it and the last pass read the stored water. One MESA solve, as WRF-Chem takes; only the stored-water diagnostic changes. (Until 2026-12-10 this was a second MESA solve with 79 passes and maps saving and restoring the salts, `mx_w_r12`, which made a reset step about 70% slower and took the water after a small salt dissolved in a pass the 80-pass solve stops on: up to 5.5% high at six cells, levels 9 to 12 in sections 6 and 7 and level 19 section 8.) |
   | r | `run_configs/set_astem_dtmax.py --check mx_w_r13.run.json` (`build_case.sh` checks `mx_w_r15` after step t) | checks that the sub-step limit is `ASTEM_calculate_dtmax` of `module_mosaic_therm.F`, the routine `chem_opt = 170` runs (`h_sub_max` = 100 s; `h_gas_l` over the sum of all liquid-integrated sections' \|phi\| kg). The seed already has it; without `--check` the script writes it. `module_mosaic_astem.F` in the same tree (MOSAIC-2, `dtchem/5` and the larger of the condensing and evaporating sums) is not called by `chem_opt = 170`; `analysis/reset_bias/tape_dtmax.py <astem.tape>` recomputes WRF-Chem's first sub-step at every level from the ASTEM tape under both rules: the first matches to 1.5e-8, the second would give 12 s everywhere |
   | s | `run_configs/add_peroxy_hold.py mx_w_r13.run.json mx_w_r14.run.json` | the map `peroxy_hold` (`CBMZColumn.<X>_call` <- `CBMZColumn.<X>_now` for the ten peroxy radicals) right before the gas-chemistry leaf; with `peroxy_per_call` = 1 (`set_case_mode.py`, #83) CBM-Z's peroxy-dependent coefficients stay at the step's entry values, as WRF-Chem's `Update_RCONST` before `INTEGRATE` leaves them (section "Gas-phase chemistry" below) |
   | t | `run_configs/set_gaschem_kpp.py mx_w_r14.run.json mx_w_r15.run.json` | the gas-chemistry leaf with WRF-Chem's KPP settings: a subcycle grouped by level (one integration per level, as KPP's one per grid cell; `static_block_lu`: each level's matrix factored over its sparsity pattern without a pivot search, as KPP's own does), controller `"KPP"` (KPP's own step-size rule, restarted every call; EarthSciIntegrator #223, D222), `dt0` 0.6 s (`Hstart`), atol 1 and WRF-Chem's real*4 rtol 0.0010000000474974513. Needs an EarthSciIntegrator build with #223 and #527 |
   | u | `run_configs/add_number_fit.py mx_w_r14.run.json mx_w_r15.run.json` | the map `number_fit` (`Aerosol.n` <- `Aerosol.n_fitted`) right after `conform_entry`, where `mosaic_dynamic_solver` calls `conform_aerosol_number`, and right after coagulation, as `mosaic_coag_1clm` ends. In the tolerance mode's run configs too |
   | v | `case/add_water_wetdep.py <case>`, `run_configs/add_particle_wetdep.py mx_w_r15.run.json mx_w_r15.run.json` | rain scavenging of the particles (WRF-Chem's `wetdep_ls` on every aerosol species) as the step's last operator, and of the stored water with them (the hysteresis water's is in the model). The tolerance mode gets the operator too, without the stored water. **Still different from WRF-Chem**: sulfuric acid vapour is scavenged with the gases' mixing, before the aerosol, where WRF-Chem scavenges it last too. In `cbmz_column.esm` the vapour's removal and its mixing are terms of one component and one species, which no run-config selector can tell apart, so moving it needs a change of that document. The 59-layer column has no rain, so there the operator changes nothing |

   `mx_w_r15.run.json` is the WRF-Chem-rule config (`mx_w_r14` with a build without #223); run it with `MSRUN_CARRY_WATER=1 MSRUN_CARRY_HYSW=1`.

   The diagnostic `case/add_stage_snapshots.py <case> <in> <out>` adds zero-tendency states that copy the aerosol
   state right after particle mixing, after the ASTEM call and after section moving (`msrun.py` saves them in
   `end_<K>.npz`) for `analysis/reset_bias/stage_compare.py`; `case/add_astem_snapshots.py <case> <in> <out>` (after
   it) adds snapshots inside the ASTEM call: the wet diameter, kg of NH3 and HNO3, the gases and the state after the
   entry MESA solve (to compare with the MOSAIC dump's `mtc_dpwet` and `mtc_kg`), the state after the non-volatile
   stage, and the diameter and kg the last sub-step used. Neither changes any other state of a WRF-Chem-rule run.

   **Tolerance**, continuing from `mx_w_upd`:

   | step | script | |
   |---|---|---|
   | i | `wrf_to_tolerance.py mx_w_upd.run.json r6_tol.run.json --reltol 1e-4` | the ASTEM subcycle by step doubling (`tolerance`), with a 100 s ceiling instead of `ASTEM_calculate_dtmax` |
   | j | `set_astem_abstol.py r6_tol.run.json` | per-state absolute tolerances (gases 1 molecule cm-3, `Aerosol.r` 1e-17, `Aerosol.n` 1e-2) |
   | k | `set_tolerance_mode.py --drop NonVol.nh3_ok r6_tol.run.json` | ROS2 ASTEM leaf without freeze or the per-gas update; regime flags held per trial, without `Rates.liquid_skip`, which changes no rate in this mode; one Jacobian per step-doubling trial (`tolerance.reuse_jacobian: "trial"`, EarthSciIntegrator D273); a first sub-step of 1 s (`tolerance.first_step`, EarthSciIntegrator #477). `NonVol.nh3_ok` is dropped from the held flags because the non-volatile stage is its own leaf here, not in the ASTEM leaf |
   | l | `tolerance_schedule.py r6_tol.run.json t_newton.run.json --mesa newton` | no WRF-Chem phase bookkeeping (`phase_jsolid`, `mesa_restart`, `phase_update`, `water_phase`, `phase_release`, `jhyst_store` dropped); the stored water written once, after the last sub-step; every MESA solve to residual 1e-10: the two before the sub-steps by pseudo-time continuation (`ptc`), the one in each sub-step by semismooth Newton with its Jacobian kept between sub-steps (`newton.chord: "subcycle"`) and pseudo-time continuation as its `recover` rung; after each of them the map `solid_salts` hands on the amount (`Mesa.e_salt` <- `Mesa.e_salt_solved`), which the exchange then holds |
   | l, then | `add_hysw_store.py t_newton.run.json t_newton.run.json` | the map `hysw_store` after the sub-steps and the stored water, as step l of the WRF-Chem-rule mode. Here a section is judged all liquid at its state at the end of the exchange; the WRF-Chem-rule mode takes the leg stored before the sub-steps (`Aerosol.jhyst_end`) |
   | l, then | `set_gaschem_groups.py t_newton.run.json t_newton.run.json` | the gas-chemistry leaf (`KPP_Rodas3`, the PI controller, relative 1e-3, absolute 1 molecule cm-3, first step 0.6 s, all as before) in a subcycle grouped by level: each level takes its own step sizes from its own error, as step t does for the WRF-Chem-rule mode, so a cell's result does not depend on the other cells of the domain. `static_block_lu` as in step t |
   | m | `set_tolerance_locate.py t_newton.run.json t_h75_N.run.json --reltol 1e-N` | the "held" configs at 1e-4, 1e-5, 1e-6 |
   | n | `set_tolerance_locate.py t_newton.run.json t_l75_N.run.json --reltol 1e-N --locate` | the "located" configs: switches located, `Rates.route_solid` held too |
   | n, then | `set_tolerance_mixing.py t_l75_N.run.json t_m75_N.run.json` | emissions, gas mixing and particle mixing as one Rodas3 leaf under error control at the config's relative tolerance, in place of a separate emissions step and one theta step each. The particles' deposition velocity (`Aerosol.vd_mixed`) is still frozen, but now over each step the leaf takes, so it follows the state from one of them to the next; before, it was held over the whole chemistry step. The leaf's error estimate does not see the error of holding it over a step. The WRF-Chem-rule mode keeps its separate steps |

   Step k also freezes the particle deposition velocity `Aerosol.vd_mixed` in the particle mixing leaf over the
   mixing step, as the WRF-Chem-rule configs do (step o) and as WRF-Chem computes it once before vertmx. Unfrozen,
   the leaf's Newton iteration evaluated it at its iterates through MOSAIC's whole thermodynamics; at the
   chem-column example's free tolerance run, chemistry step 351, an iterate with negative surface organic carbon in
   section 1 had a negative dry volume and a deposition velocity at the 0.5 m/s cap, and the fixed step failed to
   converge (see `set_tolerance_mode.py`).

   Other tolerance experiments: `tolerance_variants.py` (leaf algorithm, freeze, fixed sub-steps, MESA warm start
   and residual), `mk_mix.py ... retol` (tolerance-mode mixing: banded Rodas4, `Aerosol.vd_mixed` frozen).

With EarthSciIntegrator #215 (decision D213), a run's pure-output states, the case-only diagnostics that no other
equation reads (the stage and ASTEM snapshots, for example), are left out of the step-doubling error control, so
adding or removing one no longer changes the tolerance-mode step sizes, and results stay bit for bit. Without #215
every state of the ASTEM leaf takes part in the error control, diagnostic states included: adding or removing one
changes the step sizes, and results then agree only to the tolerance (the working case `t75` had a hand-added
mixed-route time diagnostic that no script makes). A diagnostic that another equation reads (the stored water
`Aerosol.water_out`, which coagulation, section moving and dry deposition read) is not a pure output and is
controlled either way.

A case's mode is in its model, not in its run configs: a run config of one mode planned on a case of the other mode
mixes the two. `python3 case/set_case_mode.py <case> wrf-chem|tolerance` switches a case (idempotent), except from
tolerance back to wrf-chem: the tolerance mode mounts another document for MESA's unknown, so build the case anew.

**A case from an older checkout.** The working cases of December 2026 were built from checkouts that had only part
of the stack and got the rest from `model_edits/` (each is idempotent and says which files it edits; see
`model_edits/README-kelvin-water.md` for #67). The cases' run configs are independent of that history.

## 3. Planning and running

```bash
# plan (about a minute and 2 GB for these configs); writes <case>/<plan dir>
PLAN_ONE=.../plan_one ESD_ROOT=.../EarthSciDiscretizations sbatch jobs/plan.sh <case> mx_w_r15.run.json plan_r15
# 50 steps, free and reset, WRF-Chem rule (about 1.5 minutes a step)
RUN_PLAN=.../run_plan WRFCHEM_COLUMN_RUN=... ESD_ROOT=... WRFCHEM_COLUMN_HOME=$PWD/validation/wrfchem-column \
  sbatch jobs/ms.sh <case> plan_r15 364 50 free  free_r15  1 1
  sbatch jobs/ms.sh <case> plan_r15 364 25 reset reset_r15 1 1    # and 389 25 into the same outdir
# tolerance (about 5 minutes a step on 16 threads; a few steps)
  sbatch --cpus-per-task=16 jobs/ms.sh <case> plan_l75_5 364 3 reset reset_l75_5 0 0 16
```

**Tolerance-mode reference (2026-12-12).** EarthSciIntegrator main d8e88a09 (D223, D224) plus EarthSciML/EarthSciIntegrator#233
(D227: a switch at a jump takes the regime past it; a located regime that only held regimes read need not be held),
this branch's `banded` section moving plus EarthSciML/EqWeFiC#87 (the salts present and the sulfate-poor deliquescence
table as observeds, located with the phase branch's other inputs), cases from `build_case.sh tolerance` (case `tu`:
the sulfate-poor threshold of 2, the build's default; case `tl`: the same case with the 12 `Aerosol.mode_xt_poor`
couplings and that parameter removed), `t_l75_<n>`, reset steps 364-366, 16 threads. The largest column difference
over the species between two tolerances, in units of WRF-Chem's one-step column change (`aer_ca`, about 1e-26 mol/mol
and below `Aerosol.r`'s absolute tolerance, left out); aerosol nitrate is the largest everywhere:

| case | 1e-4 vs 1e-5, steps 364 / 365 / 366 | 1e-5 vs 1e-6, steps 364 / 365 / 366 |
|---|---|---|
| tl | 3.5e-3 / 2.4e-3 / 2.0e-3 | 6.6e-4 / 4.8e-4 / 3.8e-4 |
| tu | 3.5e-3 / 2.4e-3 / 2.0e-3 | 6.5e-4 / 4.8e-4 / 3.8e-4 |

Case `tu`, step 365, down to 1e-7:

| reltol | 1e-4 | 1e-5 | 3e-6 | 1e-6 | 3e-7 |
|---|---|---|---|---|---|
| column, against the next tolerance | 2.4e-3 | 3.4e-4 | 1.3e-4 | 7.0e-5 | 3.2e-5 |
| column, against 1e-7 | 3.0e-3 | 5.8e-4 | 2.4e-4 | 1.0e-4 | 3.2e-5 |
| level 17, largest relative difference against 1e-7 | 9.5e-5 | 1.9e-5 | 8.3e-6 | 3.6e-6 | 7.3e-7 |

Level 17, section 6 nitrate at the end of step 365 is expelled at every tolerance and converges: 8.6449e-18,
8.6461e-18, 8.6463e-18, 8.6464e-18, 8.6464e-18, 8.6465e-18 (1e-4 to 1e-7) in `tu`; 8.6450e-18, 8.6462e-18,
8.6465e-18 in `tl`. Before #87, `tu` kept it at 3e-6 and 1e-6 (4.06e-13): the phase branch's switching function
jumped where letovicite fell below MESA's 0.01 mole percent, and which regime the event took depended on rounding.
`tu` and `tl` differ by 1.3e-3 to 2.4e-3 at each tolerance (nitrate). Step times (steps 364 / 365 / 366, s, two or
three runs per node): 1e-4 95 / 90 / 97 (`tu`), 118 / 113 / 122 (`tl`); 1e-5 110 / 124 / 111, 144 / 144 / 130; 1e-6
193 / 199 / 190, 189 / 194 / 189; step 365 in `tu` at 3e-6, 3e-7, 1e-7: 253, 165, 228. The earlier reference (D215
with `newton.chord`, `dense_lu` particle mixing and section moving, no Jacobian reuse) gave 1e-4 vs 1e-5 3.1e-3 /
2.2e-3 / 1.8e-3, 1e-5 vs 1e-6 6.0e-4 / 4.3e-4 / 3.4e-4. Outputs: `/scratch/ctessum/esi-tolref` on the cluster.

`multistep/msrun.py run <case> <plan> <K0> <N> free|reset <outdir>` copies the plan per step, writes the step's
forcing and start state into the derived documents' defaults and runs `run_plan` over the 60 s step:

- **reset**: every step starts from WRF-Chem's chemistry start of that step, so each step's error is that step's
  alone;
- **free**: the first step starts from WRF-Chem's, each later one from our end state plus WRF-Chem's between-step
  (dynamics) increment, unclipped (a negative is passed on and counted in `negatives.json`); errors accumulate.

`MSRUN_CARRY_WATER=1` also carries the stored aerosol water (`Aerosol.water_out`), needed by the `mx_w_r8` and later
configs, and `MSRUN_CARRY_HYSW=1` the hysteresis water (the state `Aerosol.hysw`), for both modes. Without it every
step starts from WRF-Chem's hysteresis water, so the run is told at each step which sections were last wet.

**Every state starts a step from a declared source** (2026-12-19). A state of the plan starts a step either from
WRF-Chem (reset: WRF-Chem's value at the step's start; free: our end value plus WRF-Chem's change between its
chemistry steps) or from the case's default, and then only if it is in `msrun.py`'s `DEFAULT_START` with its reason.
`msrun.py run` refuses a plan with a state in neither, and a state of kind "written" that the plan reads before it
writes it, before it runs a step. The sources from WRF-Chem are the gases of the chem array, `Aerosol.r`,
`Aerosol.n`, `Aerosol.hysw`, the carried water above and the two KPP species WRF-Chem keeps outside the chem array, `O1D` and
`O3P` (`stepdata.kpp_only`: KPP's input and output rows, which `examples/chem-column/extract_forcing.py` keeps).
In WRF-Chem the start of every step's `O1D` and `O3P` equals the end of the step before bit for bit, so a free run
carries our own. Until then both started every step from the case's fixed default, 1.1 to 5.8 times WRF-Chem's
start of `O3P` at step 200 (2.7 to 27 times at step 5). Rodas3 tolerated that start; Ros3, the method WRF-Chem
runs, rejects it, and took 3.5 times WRF-Chem's Rosenbrock steps.

**States that a frozen value reads** (2026-12-27). A leaf's frozen values are evaluated in a document of their own,
and the operator's `reads` does not name the states they depend on. `msrun.py` follows them there (`held_reads`). In
the tolerance mode the particles' frozen deposition velocity reads `Kelvin.aw` and `Mesa.e_salt`, through the wet
size, before the step writes them. A free run now carries such states from its own step before, and `end_<K>.npz`
keeps them as `carry_<state>`, so a free run can also start from a stored end. No option is needed. Before, every step
started them from the default. A reset step and a free run's first step still do, because WRF-Chem has no value for
them. In the WRF-Chem-rule mode no frozen value reads such a state, and nothing changes.

The states that may start from their default:

| state | kind | reason |
| --- | --- | --- |
| `CBMZColumn.<radical>_call` (ten peroxy radicals) | written | `peroxy_hold` writes them at the gas chemistry's start |
| `Aerosol.dp_wet_call` | written | `mtc_hold` writes it at ASTEM's call |
| `Aerosol.phase_jhyst_stored` | written | `jhyst_store` writes it after the step's MESA solve |
| `Aerosol.phase_path_held` | written | `phase_release` writes it at ASTEM's entry |
| `Aerosol.phase_mix_sub`, `Aerosol.phase_solid_sub` | written | `phase_jsolid` writes them at each sub-step's start |
| `Aerosol.water_out` | written | tolerance mode: ASTEM's water diagnostic writes it first (WRF-Chem rule: carried) |
| `Kelvin.aw` | written | `kelvin_start` writes it at ASTEM's entry (carried in a free run of the tolerance mode, see above) |
| `Aerosol.r_solid` | start | 0, MOSAIC's; written at each sub-step (WRF-Chem rule), no tendency in tolerance mode |
| `Mesa.e_salt` | start | 0, MOSAIC's start of every MESA hand-off (carried in a free run of the tolerance mode, see above) |
| `Mesa.x_salt` | start | 0, no salt solid (tolerance mode); carried in a free run with `Mesa.e_salt` |
| `MesaIon.ion_mult` | start | 0, the start of every shared-ion MESA solve (tolerance mode) | Each step keeps `end_<K>.npz` (the end
state in WRF-Chem's units); a job that stops resumes from the steps already written. `MSRUN_SERVE=1` runs every step in one `run_plan --serve` process (EarthSciIntegrator #218, D218): the plan
is loaded once and each step's forcing and start state are sent to it as the run's values, with the same results as
a plan copy per step (its log is `serve_log.txt` in the output directory). `MSRUN_KEEP_JSON=1` keeps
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
| `multistep/lam.py <case> <plan> <free> <outdir> K:lam,...` | one step from WRF-Chem's start plus lam times the free run's start error (lam = 0 is the reset step, 1 the free step) |
| `multistep/attrib.py <case> <plan> <free> <outdir> K:group,...` | one step from WRF-Chem's start with one group of start quantities (gases, small sections, section 6, other sections, water, carbonate) taken from the free run |
| `analysis/free_run/` | the round 9 free-run ammonium study: `nh4map.py` (time-mean error per level and section), `nh4ts.py`, `decomp_ms.py` (start error, reset error, amplification), `lamresp.py` (`lam.py`'s linear and rectified response), `neut.py` (neutralization ratio), `attrib_an.py` (`attrib.py`'s steps) |
| `analysis/reset_bias/` | the reset run's small signed bias outside the mid-level small sections (round 10: ASTEM's mass-transfer coefficients followed the state from sub-step to sub-step instead of being formed once per ASTEM call; fixed by #82 and step p): `resetbias.py <case> <run> 4\|1\|water` (per level and section), `stage_compare.py <case> <run> [comp] [--cells]` (which stage carries it, with `add_stage_snapshots.py`, against the MOSAIC dump's `chem_in`, `ms_rsub_bef` and `rsub_therm`) |
| `analysis/tolerance/` | tolerance convergence: `conv.py`, `conv_loc.py` (column differences between 1e-4, 1e-5, 1e-6 runs over WRF-Chem's one-step change), `order.py`, `endcmp.py`, `flags.py` (the regime flags a planned ASTEM document has, for `set_tolerance_mode.py --hold-from`) |

**Judging a WRF-Chem-rule run.** The reset run measures the chemistry step itself and is the acceptance test. A
free run's gas/particle split is not: the step map reverses and rectifies start errors near the neutralization limit
of the mid-level small sections, so a free run's ammonium split oscillates around WRF-Chem's by a few tenths of the
step change, and a slightly drifted coarse section takes up nitrate faster for tens of steps, while the
gas-plus-particle totals (NH3 + ammonium, HNO3 + nitrate, HCl + chloride) stay matched. Free runs are therefore judged by the reset runs plus the gas-plus-particle totals; `free-run-noise.md`
has the evidence (`multistep/lam.py`, `attrib.py`, `analysis/free_run/`).

## Gas-phase chemistry

WRF-Chem's CBM-Z step (`module_kpp_cbmz_mosaic_interface.F`) per grid cell: the 66 KPP variables from `chem`
(clipped at 0) in molecules cm-3, `Update_RCONST` once, `INTEGRATE` over the 60 s step (Ros3, rtol real*4 1e-3,
atol 1, `Hstart` 0.6 s, `Hmin` 0, `Hmax` 60 s, at most 100000 steps, KPP's own step-size rule restarted every call;
`ICNTRL` = 1, 0, 2: autonomous, vector tolerances, Ros3, from `chem/KPP/inc/kpp_ctrl_default.inc`), then
`chem = max(real(var, 4), 0)`. The dump `cbmz_kpp` holds the input and output of that call (`var_in`, `var_out`), the rate coefficients, photolysis rates and settings.

| script | |
|---|---|
| `multistep/gasscore.py <case> <outdir> [--steps K0-K1] [--csv f]` | every CBM-Z gas of a run against WRF-Chem: column absolute and signed error in units of WRF-Chem's own step change, level 1 and levels 2-59 apart, relative errors, the most-often-worst level, and the step change in single-precision spacings (bootstrap intervals as `metrics.py`) |
| `multistep/kppref.py <K0> <K1> wrf\|tight\|cont` | WRF-Chem's KPP step replayed in the Fortran from `var_in` (`cbmz_driver`): `wrf` with WRF-Chem's settings (asserted equal to `var_out`), `tight` converged (rtol 1e-10), `cont` converged with the coefficients updated 600 times in the step |
| `multistep/gasiso.py <plan> <K0> <N> <outdir>` | the gas-chemistry leaf alone (a run config whose other nodes sit in a never-firing `every` node) from `var_in` with the step's forcing |
| `multistep/kppcmp.py <a> <b> [K0-K1]` | two 66 x 59 KPP states (`wrf`, `tight`, `cont`, `var_out`, or a `gasiso.py` output) in units of WRF-Chem's KPP change and of its whole chemistry step change |
| `multistep/runpair.py <case> <A> <B> K0-K1` | two runs' gases against each other in units of WRF-Chem's step change (tolerance convergence) |

Findings (2026-12-11, steps 364-413, local noon to 13:00, full photolysis):

- **Peroxy-dependent coefficients** (#83, step s). With the coefficients following the state, the reset runs' worst
  gases were the lumped peroxy radical RO2 (0.09 of WRF-Chem's step change), the PAR loss operator (0.05),
  acetylperoxy (0.03), acetone peroxy and methylperoxy (0.02). The leaf alone from `var_in` gives the same numbers, and
  so does the Fortran with the coefficients continuous (`tight` against `cont`). The mechanism, rate constants and
  photolysis agree to within 8e-4 (the leaf alone against `cont`). With #83 the worst gas is at 3e-3 to 7e-3.
- **Tolerance.** WRF-Chem's own step (`wrf` against `tight`) is off its converged solution by up to 7e-3 of its KPP
  change (dinitrogen pentoxide, isoprene products, pernitric acid). Ours at rtol 1e-3 differs from rtol 1e-5 and 1e-7
  by at most 1.2e-3 of WRF-Chem's step change (`runpair.py`, full reset steps 364-366; 1e-5 against 1e-7: 1e-4).
  The converged leaf against the converged Fortran: 2e-4 (input rounding of temperature, air density, photolysis).
- **Step-size rule** (step t). Under one PI controller over the column, the leaf alone with #83 was 3e-3 to 6e-3 off
  `var_out`. With WRF-Chem's settings per level it is 1e-3 to 3e-3 off (10 steps), and the reset run's gases improve
  by about half with the signed bias gone (isoprene products' signed error -3e-3 to -4e-4); the aerosol metrics do
  not change beyond their noise. The remaining difference is in the step sequence: from the same `var_in` and the
  same first step of 0.6 s, our first Rodas3 step's error estimate is 3 to 5 times smaller than KPP's at level 1
  and up to 1000 times smaller at the top (KPP's is dominated there by atomic oxygen; KPP's analytic Jacobian
  agrees with finite differences), so KPP rejects first steps that we accept. Accepted as is (2026-12-11): the
  residual is below WRF-Chem's own tolerance error, and the bit-for-bit difference is not pursued. The cause was
  the method (2026-12-19): WRF-Chem runs KPP's Ros3 (`ICNTRL(3) = 2`), and the leaf ran Rodas3, whose error
  estimate differs. `run_configs/set_gaschem_kpp.py` now sets `KPP_Ros3`; the chem-column example's README has the
  comparison before and after. The multistep runs took about 3.5 times WRF-Chem's Rosenbrock steps with Ros3 while
  `msrun.py` started the two oxygen atoms O1D and O3P from the case's fixed value; since they start from WRF-Chem's
  (see "Every state starts a step from a declared source"), steps 200–204 take 362.8 against KPP's 361.8.
- **Isoprene products in free runs** (`mx_w_r15`) drift up to 0.017 of WRF-Chem's step change (signed +0.015; 0.04 by
  step 409), all at levels 18 to 23, where the relative error grows steadily to 5.6e-4 by step 412. It is the
  accepted step-sequence difference above, accumulating: at those levels a reset step is +1.0e-5 to +1.6e-5
  relative off WRF-Chem, the same as the gas-chemistry leaf alone from `var_in` (+9.9e-6 over steps 364-373), so
  mixing, emissions and deposition add nothing. Isoprene products live about an hour there, so a free run keeps
  97-100% of a start error from one step to the next, and the per-step differences add up. Levels 19 to 22 (and 1 to 6)
  are where KPP rejects the 0.6 s first step five or six times and then takes 16 to 19 steps; we take 5 steps
  without a rejection. Both solvers are about +7.5e-5 per step off the converged solution there (WRF-Chem's own
  error, 3.75e-3 over the 50 steps); ours is about 13% larger. Under `mx_w_r14`'s single PI controller the reset
  error there was -6.6e-5 per step but did not build up in the free run (0.011). The drift is not single-precision
  storage (it is thousands of spacings), nor the O1D and O3P start values or clipping.
  `multistep/gasts.py` (per-step signed errors) and `multistep/gaslev.py` (per level) show it.
- **Methane** stays at 0.04 of WRF-Chem's step change in the reset runs (signed -0.01) and drifts to 0.6 in free
  runs: its step change is about 25 single-precision spacings, and WRF-Chem stores `chem` in real*4, so the error
  is about one spacing per step.
- Not modelled: WRF-Chem's clip at 0 and real*4 rounding at KPP's exit (our end states have negatives of order
  1e-25 molecules cm-3); WRF-Chem's O1D and O3P carried between steps (lifetimes of microseconds).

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
