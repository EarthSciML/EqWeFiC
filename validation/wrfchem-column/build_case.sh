#!/bin/bash
# Build a MOSAIC single-column comparison case from an EqWeFiC checkout, in one of the two modes.
#
# usage: build_case.sh wrf-chem|tolerance <eqwefic checkout> <case dir> [step]
#
#   <eqwefic checkout>  a checkout holding the MOSAIC stack (EqWeFiC #61-#76 and #78-#83, all on main). Its
#                       components/, couplings/ and lib/ are copied into the case.
#   <case dir>          the case to write (replaced if it exists); <case dir>.base is the intermediate case of
#                       make_aerosol_case.py (removed at the end).
#   step                the chemistry step (ktau) whose WRF-Chem start and forcing become the case's defaults
#                       (default 364; the multi-step driver replaces them at every step anyway).
#
# Needs WRFCHEM_COLUMN_RUN (the WRF-Chem run of jobs/wrf_span.sh) for the step's defaults, and python3 with numpy
# and netCDF4. Runs in a few minutes on a login node (no solver runs); see README.md for what each script does.
#
# wrf-chem   the WRF-Chem-rule (validation) case and run config couplings/mx_w_r15.run.json: every ASTEM, MESA,
#            Kelvin and section-moving procedure as WRF-Chem does it, so a step reproduces WRF-Chem's.
# tolerance  the converged (science) case and run configs couplings/t_h75_{4,5,6}.run.json ("held") and
#            t_l75_{4,5,6}.run.json ("located"): ASTEM sub-steps by step-doubling error control at reltol 1e-4..1e-6;
#            t_m75_{4,5,6}.run.json: t_l75 with emissions and vertical mixing in one leaf under error control.
set -euo pipefail
MODE=$1; SRC=$(cd "$2" && pwd); CASE=$3; STEP=${4:-364}
H=$(cd "$(dirname "$0")" && pwd)
PY=${PYTHON:-python3}
case $MODE in wrf-chem|tolerance) ;; *) echo "mode: wrf-chem or tolerance" >&2; exit 2;; esac
rm -rf "$CASE" "$CASE.base"

# 1. the case: the checkout's documents, the step-364 test's values as defaults, Kelvin and MESA unknowns mounted,
#    the mode's switches (set_case_mode.py)
$PY "$H/case/make_aerosol_case.py" "$SRC" "$CASE.base" --test eqatmchem_scm_aerosol_step$STEP --mode $MODE
# 2. defaults: WRF-Chem's chemistry start of the step and the step's forcing
$PY "$H/multistep/msrun.py" case "$CASE.base" "$CASE" $STEP
rm -rf "$CASE.base"
CASE=$(cd "$CASE" && pwd)
# 3. case-only diagnostics of the multi-step comparison (the stored aerosol water and how it is carried)
$PY "$H/case/add_water_out_diag.py" "$CASE"
$PY "$H/case/add_water_phase_diag.py" "$CASE"
$PY "$H/case/add_water_transfer_diag.py" "$CASE"
$PY "$H/case/add_water_update_diag.py" "$CASE"
$PY "$H/case/add_water_nuc_diag.py" "$CASE"

# 4. run configs, from the seed (the WRF-Chem-rule multi-step config of 2026-12-07)
C=$CASE/couplings
R=$H/run_configs
cp "$R/seeds/mx_w.run.json" "$C/mx_w.run.json"
cd "$C"
$PY "$R/add_form_elec_map.py" mx_w.run.json                        # form_electrolytes after each sub-step (#65)
$PY "$R/add_nonvol_runcfg.py" --part all --mode wrf mx_w.run.json  # non-volatile stage, per-gas update (#68, #69)
$PY "$R/add_kelvin_pass_nodes.py" --mode wrf mx_w.run.json         # Kelvin pass maps, stored water (#67)
$PY "$R/mk_r3_wrf.py" mx_w.run.json mx_w_r3.run.json               # WRF-Chem's ASTEM order
$PY "$R/mk_r3_variants.py" mx_w_r3.run.json mx_w_exact.run.json exact
$PY "$R/mk_r4_restart.py" mx_w_exact.run.json mx_w_rsh.run.json rsh   # MESA update restart (#72)
$PY "$R/add_form_elec_map.py" mx_w_rsh.run.json                    # again: phase_jsolid with the mixed route (#74)
$PY "$R/mk_r5_update.py" mx_w_rsh.run.json mx_w_upd.run.json        # WRF-Chem's phase-update tests (#73)

if [ $MODE = wrf-chem ]; then
  $PY "$H/case/add_drydep_stored_water.py" "$CASE"                   # dry deposition reads the stored water
  $PY "$R/mk_r7_growth.py" mx_w_upd.run.json mx_w_r7.run.json        # section moving reads the whole ASTEM growth
  $PY "$H/case/apply_secmove_finite.py" "$CASE" "$SRC" mx_w_r7.run.json mx_w_r8s.run.json   # finite remap (#76)
  $PY "$R/add_hysw_store.py" mx_w_r8s.run.json mx_w_r8.run.json        # hysteresis water stored after ASTEM
  $PY "$H/case/add_water_mixing.py" "$CASE"                          # stored water mixed
  $PY "$H/case/apply_secmove_gasclip.py" "$CASE" "$SRC"              # host gases clipped at section moving (#78)
  $PY "$H/case/apply_mix_fidelity_case.py" "$CASE" mx_w_r8.run.json mx_w_r10.run.json  # epsilc floor, carbonate (#81)
  $PY "$R/add_mtc_hold.py" mx_w_r10.run.json mx_w_r11.run.json         # kg once per ASTEM call (#82)
  $PY "$R/add_mesa_lag_water.py" "$CASE" mx_w_r11.run.json mx_w_r13.run.json  # stored water at MESA's last evaluation
  $PY "$R/add_peroxy_hold.py" mx_w_r13.run.json mx_w_r14.run.json       # CBM-Z's RCONST once per chemistry step
  $PY "$R/set_gaschem_kpp.py" mx_w_r14.run.json mx_w_r15.run.json       # WRF-Chem's KPP settings per level (D222)
  $PY "$R/add_number_fit.py" mx_w_r14.run.json mx_w_r15.run.json       # numbers fitted to their sections
  $PY "$H/case/add_water_wetdep.py" "$CASE"                          # rain scavenging of the stored water
  $PY "$R/add_particle_wetdep.py" mx_w_r15.run.json mx_w_r15.run.json   # and of the particles, last in the step
  $PY "$R/set_astem_dtmax.py" --check mx_w_r15.run.json               # the sub-step limit is module_mosaic_therm.F's
  echo "WRF-Chem-rule run config: $C/mx_w_r15.run.json (run with MSRUN_CARRY_WATER=1 MSRUN_CARRY_HYSW=1;"
  echo "  mx_w_r14.run.json with an EarthSciIntegrator build without controller \"KPP\", #223)"
else
  $PY "$R/wrf_to_tolerance.py" mx_w_upd.run.json r6_tol.run.json --reltol 1e-4
  $PY "$R/set_astem_abstol.py" r6_tol.run.json
  $PY "$R/set_tolerance_mode.py" --drop NonVol.nh3_ok r6_tol.run.json
  $PY "$R/tolerance_schedule.py" r6_tol.run.json t_newton.run.json --mesa newton
  $PY "$R/add_hysw_store.py" t_newton.run.json t_newton.run.json         # hysteresis water stored after the exchange
  $PY "$R/set_gaschem_groups.py" t_newton.run.json t_newton.run.json     # the gas chemistry per level
  $PY "$R/add_number_fit.py" t_newton.run.json                         # numbers fitted to their sections
  $PY "$R/add_particle_wetdep.py" t_newton.run.json t_newton.run.json    # rain scavenging of the particles
  for n in 4 5 6; do
    $PY "$R/set_tolerance_locate.py" t_newton.run.json t_h75_$n.run.json --reltol 1e-$n
    $PY "$R/set_tolerance_locate.py" t_newton.run.json t_l75_$n.run.json --reltol 1e-$n --locate
    $PY "$R/set_tolerance_mixing.py" t_l75_$n.run.json t_m75_$n.run.json   # emissions and mixing in one leaf
  done
  echo "tolerance run configs: $C/t_h75_{4,5,6}.run.json, $C/t_l75_{4,5,6}.run.json, $C/t_m75_{4,5,6}.run.json"
fi
