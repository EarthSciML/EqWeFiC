# Design history: the round 3 plan (2026-12-07) and round 7

Working notes kept while the comparison was built, copied as they were except that paths on the cluster's scratch
disk are replaced by where the scripts now live. "scripts/" below is this directory's run_configs/, case/ and
multistep/; case names (ms364g, ms364f, ms364r7w, ...) are the working cases of December 2026, not in the repository.
The README has the pipeline as it stands; this file is the record of why the pieces are as they are.

## Round 3 plan (from the previous agent's hand-back, 2026-12-07)

Open EqWeFiC draft PR stack: #61 particle emissions; #62 section moving after ASTEM (on #61);
#64 gas emissions split (on #62); #65 form_electrolytes per sub-step + solid-evaporation cap (on #62),
branch substep-form-electrolytes.
Running jobs: 13063454 (#65's 2-3 step check), 13063385/6/7 (50-step mixing-only runs, cases/ms364g/free_mx_w, reset_mx_w).

## Sulfuric acid and MSA condensation (user approved: split like WRF-Chem)
WRF ASTEM_non_volatiles (module_mosaic_therm.F 8142-8391), once per 60 s step before the semi-volatile sub-steps:
exact exponential decay of H2SO4 and MSA, split among sections by kg_b; N2O5 uptake only if n2o5_flag (check);
NH3 co-uptake per section without Na/Ca salts = min(2*SO4 gain + MSA gain, the section's share of exponential NH3 uptake);
then conform_electrolytes(jtotal) and phase state in every section.
Plan: new component components/aerosol/mosaic/astem_non_volatiles.esm mounted as NonVol. Rate kg_b*gas*phi(K*dt_nv),
K=sum kg_b, phi(x)=(1-e^-x)/x, phi(0)=1; dt_nv parameter default 0; WRF-rule run config binds dt_nv with bind_dt: node and
one Forward Euler step then reproduces WRF exactly (no solver logic in .esm). NH3 co-uptake is WRF's finite-interval form,
active only when dt_nv>0 (document). Remove H2SO4/MSA from Rates.daer in astem_rate_assembly.esm.
WRF-rule schedule: Kelvin+MESA solves first (entry water), NonVol leaf (Forward Euler, dt: step, frozen kg), second conform map, then ASTEM sub-steps.
Tolerance mode: same leaf, adaptive Rodas4 at run tolerance, dt_nv unbound. Tests vs WRF tape records around ASTEM_non_volatiles.

## Small-section chloride (user approved: per-gas update like WRF-Chem, WRF-rule mode only)
WRF updates gas from total mass balance (~5960-5975) and each section's liquid as aer=(aer+h*kg*gas)/(1+h*kg*Heff).
Plan: EqWeFiC map with sub-step length h via bind_dt: node, replacing the linearized liquid-route leaf in WRF-rule mode. Tolerance mode keeps coupled form.

## Kelvin one-pass (user approved: WRF-style map, WRF-rule mode only)
WRF aerosol_phase_state Kelvin loop starts aw=RH, stops when relative update <= 1e-2; sections with Kelvin factor < 1.01 keep aw=RH.
Plan: EqWeFiC map in WRF's fixed procedure (like the tiny seed, PR #50) writing Kelvin.aw, used in WRF-rule mode instead of the Newton Kelvin solve.
Check first whether a map can target an algebraic unknown; if not, feed the parameter the solve would set; report rather than work around.

## Water diagnostic (approved)
Add Aerosol.water_zsr from Zsr.water and water_rsub_zsr = water_zsr/conv2a. WRF-rule mode: map inside the ASTEM subcycle right after tiny_seed
(keeps last sub-step start's value as WRF does). Tolerance mode: end-of-step Zsr.water. Investigate remaining ~2% column-wide water gap above level 2.
(The water-trace scripts of that investigation are not kept.)

## Integration (after the above)
Apply all idempotent case edit scripts to a fresh copy of cases/ms364g (gas-emissions split applied with --json). WRF-rule config from mx_w.run.json,
tolerance from mx_tol1e-4_w / mx_tol1e-5_w. Re-plan with jobs/plan.sh. 50-step free and reset with jobs/ms.sh (reset in two 25-step chunks from 364 and 389).
3 reset steps each at 1e-4 and 1e-5. Tables: multistep/stats.py <case> <outdir>; multistep/summary.py <case> <free> <reset> --levs 1 --steps 364,370,380,400,413.
Negatives in each outdir's negatives.json. "Before" tables: free_sm_w / reset_sm_w and free_smth_w / reset_smth_w in cases/ms364f.

## Round 7 (2026-12-09, drift investigation; case ms364r7w)
Case-only fixes: run_configs/mk_r7_growth.py (section moving reads the growth over the whole ASTEM call, the non-volatile
stage included, as move_sections' drymass_pregrow is saved before astem) and case/add_drydep_stored_water.py (dry
deposition reads the stored water at the step's start, as mosaic_drydep_1clm reads rsub water; run msrun.py with
MSRUN_CARRY_WATER=1). Mid-level (levels 8-17, sections 1-4) free-run drift is sensitivity amplification, not a process
difference: analysis/drift/ (decomp.py, perlev.py, lamcmp.py).
