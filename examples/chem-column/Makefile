# Single-column WRF-Chem chem_opt = 170 (CBM-Z + 8-section MOSAIC) over 430 chemistry steps of 60 s, against
# EqWeFiC's EqAtmChem column with MOSAIC's aerosol as state, in WRF-Chem-rule and tolerance mode.
.DEFAULT_GOAL := run
.DELETE_ON_ERROR:
SHELL := /bin/sh
ROOT := $(abspath ../..)
VAL := $(ROOT)/validation/wrfchem-column
BUILD := $(CURDIR)/.build
SRC := $(BUILD)/src
WRF := $(SRC)/WRF
RUN := $(BUILD)/wrf-run
CASES := $(BUILD)/cases
RUNS := $(BUILD)/runs
PYTHON3 ?= python3
PY := $(BUILD)/venv/bin/python
ESM := $(BUILD)/target/release/esm
RUN_PLAN := $(BUILD)/target/release/examples/run_plan
FORCING := $(BUILD)/forcing.npz
WRFOUT := $(RUN)/wrfout_d01_1997-06-20_12:00:00
JOBS ?= 2
# run_plan --threads: the levels of the grouped gas-chemistry and ASTEM subcycles on threads (no result changes).
THREADS ?= 16
STEPS := 430
RULE_CONFIG := mx_w_r15
TOL_CONFIG := t_l75_5

export ESD_ROOT := $(SRC)/EarthSciDiscretizations
export OMP_NUM_THREADS := 1
export OPENBLAS_NUM_THREADS := 1
# The validation scripts (validation/wrfchem-column): their Python, the WRF-Chem run and its compact forcing.
export PYTHON := $(PY)
export WRFCHEM_COLUMN_RUN := $(RUN)
export WRFCHEM_COLUMN_FORCING := $(FORCING)
RUN_PLAN_THREADS := $(BUILD)/run_plan_threads
export MSRUN_SERVE := 1
# COMPILER=xla runs the four runs with every document of the plans built by EarthSciAST's XLA compiler (run_plan
# --compiler xla, from the XLA pins below), on the same host stepper, into .build/runs-xla; the cases and plans are
# the native runs'. compare-xla compares those runs with the native ones and with WRF-Chem.
COMPILER ?= native
ifeq ($(COMPILER),xla)
RUNS := $(BUILD)/runs-xla
RUN_PLAN_THREADS := $(BUILD)/run_plan_threads_xla
else ifneq ($(COMPILER),native)
$(error COMPILER must be native or xla, not $(COMPILER))
endif

# These are commits on main, but EarthSciIntegrator's: the head of EarthSciIntegrator PR #250 (newton.shift,
# decision D235; branch newton-lm-shift of the ctessum-claude fork, on main at b0c9bce6), which the tolerance mode's
# shared-ion MESA solve needs (validation/wrfchem-column/run_configs/tolerance_schedule.py, EqWeFiC #97). Once #250
# is merged, point INTEGRATOR_URL at EarthSciML and INTEGRATOR_REV at a main commit.
AST_REV := 2c67560b1e2b5bdcef6399b1caaa07f6bdbdb5a0
DIFF_REV := 2773c5fab7402c8e061c8ddb6477300c3954377e
INTEGRATOR_URL := https://github.com/ctessum-claude/EarthSciIntegrator.git
INTEGRATOR_REV := c0eedf274aa84879cf996230a30e97a383936702
ESD_REV := c0d7fa4c371f91448ff0a04f743e2f96cbc12e2e
# The XLA run_plan (COMPILER=xla) builds from its own pins: EarthSciAST with EarthSciAST PR #1064 (recurrence sweeps
# and branch joins in the XLA emitter; branch xla-chem-column of the ctessum-claude fork, EarthSciSerialization by
# name) and EarthSciIntegrator with PR #251 (run_plan --compiler; branch run-plan-compiler of the ctessum-claude
# fork). Both are on main at commits after the native pins; the native build is unchanged. Once both are merged, point
# the URLs at EarthSciML and the revisions at main commits. XLA_EXTENSION_VERSION is the prebuilt xla_extension
# release that EarthSciAST's scripts/fetch-xla-extension.sh fetches and checks.
XLA_AST_URL := https://github.com/ctessum-claude/EarthSciSerialization.git
XLA_AST_REV := 0f8d546f45e515d9acf5b920c64e2bb9dd0fe10b
XLA_INTEGRATOR_URL := https://github.com/ctessum-claude/EarthSciIntegrator.git
XLA_INTEGRATOR_REV := cd43526195d19bdb85d7d45eaed548807f1f7922
XLA_EXTENSION_VERSION := 0.11.0
XLA_EXTENSION_DIR := $(BUILD)/xla/xla_extension-$(XLA_EXTENSION_VERSION)-cpu/xla_extension
RUN_PLAN_XLA := $(BUILD)/target-xla/release/examples/run_plan
# EqWeFiC's instrumented WRF-Chem (WRF v4.8.0 with JSON dumps around each chemistry process): branch
# earthsciml-instrumented-chem170-example of the ctessum-claude fork, which is earthsciml-instrumented-chem170 at
# 57535398 (the build the validation runs used) plus one commit listing module_esm_mesa_tape in chem/Makefile_org,
# so that a clean build with KPP links.
WRF_URL := https://github.com/ctessum-claude/WRF.git
WRF_REV := aceda1d770e2b437b6f5bad9290a2fec96ccc8dd

FETCH := $(ROOT)/examples/thunderstorm/fetch.sh

.PHONY: run build build-xla reference cases plan free-wrf-chem free-tolerance reset-wrf-chem reset-tolerance compare \
    compare-xla clean
run: free-wrf-chem free-tolerance
build: $(ESM) $(RUN_PLAN)
reference: $(BUILD)/reference.done
cases: $(CASES)/wrf-chem.done $(CASES)/tolerance.done
plan: $(addprefix $(CASES)/,wrf-chem/plan.done wrf-chem/plan-first.done tolerance/plan.done tolerance/plan-first.done)
free-wrf-chem: $(RUNS)/free-wrf-chem.done
free-tolerance: $(RUNS)/free-tolerance.done
reset-wrf-chem: $(RUNS)/reset-wrf-chem.done
reset-tolerance: $(RUNS)/reset-tolerance.done
# The WRF-Chem-rule runs are required; the tolerance runs (about 11 hours each) are included when they exist.
compare: $(BUILD)/runs/free-wrf-chem.done $(BUILD)/runs/reset-wrf-chem.done $(BUILD)/python.done
	$(PY) compare.py $(BUILD)
	$(PY) viz/plot.py $(BUILD)
build-xla: $(RUN_PLAN_XLA)
# The XLA runs against the native runs (at every step both have: bitwise or not, the largest relative difference)
# and, as compare does for the native runs, against WRF-Chem (in .build/compare-xla).
compare-xla: $(BUILD)/python.done
	$(PY) compare_compilers.py $(BUILD)/runs $(BUILD)/runs-xla | tee $(BUILD)/compare-xla-native.txt
	$(PY) compare.py $(BUILD) runs-xla compare-xla
	$(PY) viz/plot.py $(BUILD) compare-xla

$(SRC)/EarthSciAST/.pin-$(AST_REV):
	$(FETCH) https://github.com/EarthSciML/EarthSciAST.git $(AST_REV) $(SRC)/EarthSciAST
$(SRC)/EarthSciASTDiff/.pin-$(DIFF_REV):
	$(FETCH) https://github.com/EarthSciML/EarthSciASTDiff.git $(DIFF_REV) $(SRC)/EarthSciASTDiff
$(SRC)/EarthSciIntegrator/.pin-$(INTEGRATOR_REV):
	$(FETCH) $(INTEGRATOR_URL) $(INTEGRATOR_REV) $(SRC)/EarthSciIntegrator
$(ESD_ROOT)/.pin-$(ESD_REV):
	$(FETCH) https://github.com/EarthSciML/EarthSciDiscretizations.git $(ESD_REV) $(ESD_ROOT)
$(WRF)/.pin-$(WRF_REV):
	$(FETCH) $(WRF_URL) $(WRF_REV) $(WRF) --submodules

PINS := $(addprefix $(SRC)/,EarthSciAST/.pin-$(AST_REV) EarthSciASTDiff/.pin-$(DIFF_REV) EarthSciIntegrator/.pin-$(INTEGRATOR_REV))
$(ESM) $(RUN_PLAN) &: build-cli.sh cli-cargo-lock.patch run-plan-cargo-lock.patch $(PINS)
	CARGO_BUILD_JOBS=$(JOBS) ./build-cli.sh $(BUILD)

$(BUILD)/run_plan_threads: $(RUN_PLAN)
	printf '#!/bin/sh\nexec %s --threads %s "$$@"\n' $(RUN_PLAN) $(THREADS) > $@
	chmod +x $@

$(SRC)/xla/EarthSciAST/.pin-$(XLA_AST_REV):
	$(FETCH) $(XLA_AST_URL) $(XLA_AST_REV) $(SRC)/xla/EarthSciAST
$(SRC)/xla/EarthSciIntegrator/.pin-$(XLA_INTEGRATOR_REV):
	$(FETCH) $(XLA_INTEGRATOR_URL) $(XLA_INTEGRATOR_REV) $(SRC)/xla/EarthSciIntegrator
$(XLA_EXTENSION_DIR)/.done: $(SRC)/xla/EarthSciAST/.pin-$(XLA_AST_REV)
	$(SRC)/xla/EarthSciAST/scripts/fetch-xla-extension.sh --dest $(BUILD)/xla
	touch $@
$(RUN_PLAN_XLA): build-run-plan-xla.sh run-plan-cargo-lock.patch $(XLA_EXTENSION_DIR)/.done \
    $(SRC)/xla/EarthSciAST/.pin-$(XLA_AST_REV) $(SRC)/xla/EarthSciIntegrator/.pin-$(XLA_INTEGRATOR_REV) \
    $(SRC)/EarthSciASTDiff/.pin-$(DIFF_REV)
	CARGO_BUILD_JOBS=$(JOBS) ./build-run-plan-xla.sh $(BUILD) $(XLA_EXTENSION_DIR)
$(BUILD)/run_plan_threads_xla: $(RUN_PLAN_XLA)
	printf '#!/bin/sh\nLD_LIBRARY_PATH=%s/lib$${LD_LIBRARY_PATH:+:$$LD_LIBRARY_PATH} exec %s --threads %s --compiler xla "$$@"\n' \
	    $(XLA_EXTENSION_DIR) $(RUN_PLAN_XLA) $(THREADS) > $@
	chmod +x $@

$(BUILD)/python.done: requirements.txt
	$(PYTHON3) -m venv $(BUILD)/venv
	$(PY) -m pip install -r requirements.txt
	touch $@

# ---------------------------------------------------------------- the WRF-Chem reference
# WRF's legacy build wants one netCDF prefix holding both the C and the Fortran library.
$(BUILD)/netcdf/.done:
	mkdir -p $(BUILD)/netcdf/include $(BUILD)/netcdf/lib $(BUILD)/netcdf/bin
	for f in netcdf.inc netcdf.mod typesizes.mod; do ln -sf "$$(nf-config --includedir)/$$f" $(BUILD)/netcdf/include/; done
	ln -sf "$$(nc-config --includedir)/netcdf.h" $(BUILD)/netcdf/include/
	ln -sf "$$(gcc -print-file-name=libnetcdf.so)" "$$(gfortran -print-file-name=libnetcdff.so)" $(BUILD)/netcdf/lib/
	ln -sf "$$(command -v nc-config)" "$$(command -v nf-config)" $(BUILD)/netcdf/bin/
	touch $@

# Serial GNU build (configure option 32, no nesting) of em_scm_xy with chemistry and KPP, real32 as WRF-Chem runs.
WRF_ENV := NETCDF=$(BUILD)/netcdf WRF_EM_CORE=1 WRF_NMM_CORE=0 WRF_DA_CORE=0 WRF_PLUS_CORE=0 WRF_CHEM=1 WRF_KPP=1 \
    YACC='yacc -d' FLEX_LIB_DIR="$$(dirname "$$(gcc -print-file-name=libfl.a)")"
$(BUILD)/wrf-build.done: $(WRF)/.pin-$(WRF_REV) $(BUILD)/netcdf/.done
	cd -P $(WRF) && printf '32\n0\n' | env $(WRF_ENV) ./configure > configure.log 2>&1
	cd -P $(WRF) && env $(WRF_ENV) ./compile -j $(JOBS) em_scm_xy > compile.log 2>&1
# On a clean tree the KPP coupler's registry pass runs before the main one has written
# Registry/io_boilerplate_temporary.inc, so KPP's code is not generated; the second pass has it.
	cd -P $(WRF) && test -x main/wrf.exe || env $(WRF_ENV) ./compile -j $(JOBS) em_scm_xy > compile2.log 2>&1
	test -x $(WRF)/main/wrf.exe && test -x $(WRF)/main/ideal.exe
	touch $@

$(RUN)/namelist.input: wrf/namelist.input wrf/input_sounding wrf/input_soil wrf/force_ideal.cdl $(WRF)/.pin-$(WRF_REV)
	mkdir -p $(@D)
	cp wrf/input_sounding wrf/input_soil $(@D)/
	ncgen -k classic -o $(@D)/force_ideal.nc wrf/force_ideal.cdl
	for f in GENPARM.TBL LANDUSE.TBL SOILPARM.TBL VEGPARM.TBL RRTM_DATA; do cp $(WRF)/run/$$f $(@D)/; done
	cp wrf/namelist.input $@

$(RUN)/wrfinput_d01: $(RUN)/namelist.input $(BUILD)/wrf-build.done
	cd $(RUN) && $(WRF)/main/ideal.exe > ideal.log 2>&1
	grep -F "SUCCESS COMPLETE IDEAL INIT" $(RUN)/ideal.log
	test -s $@

# Synthetic hourly anthropogenic emissions (the column has no inventory).
$(RUN)/wrfchemi.done: wrf/make_wrfchemi.py $(RUN)/wrfinput_d01 $(BUILD)/python.done
	$(PY) wrf/make_wrfchemi.py $(RUN)/wrfinput_d01 $(RUN)
	touch $@

# 430 minutes with one-minute history; every chemistry process of every step dumped (about 28 MB a step).
# wrf.exe can crash in its exit handlers after it has finished (a library's cleanup at exit), so its own success
# line decides.
$(BUILD)/wrf.done: $(RUN)/wrfchemi.done
	rm -rf $(RUN)/dumps $(RUN)/wrfout_d01_*
	mkdir -p $(RUN)/dumps
	cd $(RUN) && ESM_DUMP=cbmz_kpp,chem_vertmx,wesely,emissions,wetdep_ls,mosaic,mosaic_drydep \
	    ESM_DUMP_CALLS=all ESM_DUMP_DIR=$(RUN)/dumps $(WRF)/main/wrf.exe > wrf.log 2>&1 || true
	grep -F "SUCCESS COMPLETE WRF" $(RUN)/wrf.log
	touch $@

# Keep only what the drivers read (extract_forcing.py), check it against the history, then delete the dumps.
$(BUILD)/reference.done: $(BUILD)/wrf.done extract_forcing.py
	$(PY) extract_forcing.py $(RUN)/dumps $(WRF)/Registry/registry.chem $(WRFOUT) $(STEPS) $(FORCING)
	rm -rf $(RUN)/dumps
	touch $@

# ---------------------------------------------------------------- cases and plans
CASE_INPUTS := $(BUILD)/reference.done $(BUILD)/python.done $(shell find $(ROOT)/components $(ROOT)/couplings \
    $(ROOT)/lib $(VAL) -name '*.esm' -o -name '*.py' -o -name '*.sh' -o -name '*.run.json' | grep -v '/\.build/')
# The case of each mode (wrf-chem, tolerance) and its two plans; the planner's messages go to plan.log and
# plan-first.log in the case. Steps 1 and 2 have no vertical mixing or dry deposition (WRF-Chem calls dry_dep_driver
# from step 3), so their plan comes from first.run.json (first_steps.py).
define CASE_RULES
$$(CASES)/$(1).done: $$(CASE_INPUTS)
	mkdir -p $$(CASES)
	bash $$(VAL)/build_case.sh $(1) $$(ROOT) $$(CASES)/$(1) > $$(CASES)/$(1).log 2>&1
	touch $$@

$$(CASES)/$(1)/plan.done: $$(CASES)/$(1).done $$(ESM) $$(ESD_ROOT)/.pin-$$(ESD_REV)
	rm -rf $$(CASES)/$(1)/plan
	cd $$(CASES)/$(1)/couplings && $$(ESM) plan $(2).run.json --out ../plan > ../plan.log 2>&1
	touch $$@

$$(CASES)/$(1)/plan-first.done: $$(CASES)/$(1).done first_steps.py $$(ESM) $$(ESD_ROOT)/.pin-$$(ESD_REV)
	rm -rf $$(CASES)/$(1)/plan-first
	$$(PY) first_steps.py $$(CASES)/$(1)/couplings/$(2).run.json $$(CASES)/$(1)/couplings/first.run.json
	cd $$(CASES)/$(1)/couplings && $$(ESM) plan first.run.json --out ../plan-first > ../plan-first.log 2>&1
	touch $$@
endef
$(eval $(call CASE_RULES,wrf-chem,$(RULE_CONFIG)))
$(eval $(call CASE_RULES,tolerance,$(TOL_CONFIG)))

# ---------------------------------------------------------------- runs
# A run's steps 1 and 2 use the first-steps plan, the rest the case's plan. msrun.py resumes a run from the steps it
# has already written (end_<step>.npz), so its second call starts at step 3, and a stopped run continues where it
# stopped. free: our end state plus WRF-Chem's between-step increment starts the next step; reset: every step
# starts from WRF-Chem's state. The WRF-Chem-rule runs carry the stored aerosol water and hysteresis water between
# steps (MSRUN_CARRY_WATER, MSRUN_CARRY_HYSW), as WRF-Chem carries them in chem.
CARRY_wrf-chem := MSRUN_CARRY_WATER=1 MSRUN_CARRY_HYSW=1
CARRY_tolerance :=
define RUN_RULE
$$(RUNS)/$(1)-$(2).done: $$(CASES)/$(2)/plan.done $$(CASES)/$(2)/plan-first.done $$(RUN_PLAN_THREADS)
	mkdir -p $$(RUNS)/$(1)-$(2)
	cd $$(CASES)/$(2)/couplings && env RUN_PLAN=$$(RUN_PLAN_THREADS) $$(CARRY_$(2)) $$(PY) -u \
	    $$(VAL)/multistep/msrun.py run $$(CASES)/$(2) $$(CASES)/$(2)/plan-first 1 2 $(1) $$(RUNS)/$(1)-$(2) \
	    >> $$(RUNS)/$(1)-$(2)/log.txt 2>&1
	cd $$(CASES)/$(2)/couplings && env RUN_PLAN=$$(RUN_PLAN_THREADS) $$(CARRY_$(2)) $$(PY) -u \
	    $$(VAL)/multistep/msrun.py run $$(CASES)/$(2) $$(CASES)/$(2)/plan 1 $$(STEPS) $(1) $$(RUNS)/$(1)-$(2) \
	    >> $$(RUNS)/$(1)-$(2)/log.txt 2>&1
	touch $$@
endef
$(foreach m,free reset,$(foreach k,wrf-chem tolerance,$(eval $(call RUN_RULE,$(m),$(k)))))

clean:
	rm -rf -- "$(CURDIR)/.build"
