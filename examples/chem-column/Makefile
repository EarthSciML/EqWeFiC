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
# TOL_CONFIG advances emissions and mixing in one leaf; TOL_FIRST_CONFIG, its source, still has them as separate leaves,
# which first_steps.py needs for the plan of steps 1 and 2 (no mixing).
TOL_CONFIG := t_m75_5
TOL_FIRST_CONFIG := t_l75_5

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

# EarthSciASTDiff 0.9.7 is a release. EarthSciIntegrator is a commit of its main, for the gas chemistry's
# `static_block_lu` (PR #527) and the tolerance mode's `tolerance.first_step` (PR #477), which are in no release yet, and
# EarthSciAST is the commit that it pins. The CLI and the runner both build with these sources, as path patches
# (cli-cargo-lock.patch, run-plan-cargo-lock.patch), so the planner and the runner share one EarthSciAST.
AST_REV := 1f6db6d7d063705f7e35f8032e303e3b82000edc
DIFF_REV := 56acb7e8ee39bb200abea44be9bd931d183ce003
INTEGRATOR_URL := https://github.com/EarthSciML/EarthSciIntegrator.git
INTEGRATOR_REV := 93c59b5df2db95d3e7b05d0a354156209fc7e2ee
ESD_REV := c0d7fa4c371f91448ff0a04f743e2f96cbc12e2e
# The XLA run_plan (COMPILER=xla) builds from its own checkouts of the same commits as the native pins (EarthSciAST
# PR #1064, the XLA emitter's recurrence sweeps, and EarthSciIntegrator PR #251, run_plan --compiler, are on both
# mains), with the integrator's `xla` feature, into its own target directory. XLA_EXTENSION_VERSION is the prebuilt
# xla_extension release that EarthSciAST's scripts/fetch-xla-extension.sh fetches and checks.
XLA_AST_URL := https://github.com/EarthSciML/EarthSciAST.git
XLA_AST_REV := $(AST_REV)
XLA_INTEGRATOR_URL := $(INTEGRATOR_URL)
XLA_INTEGRATOR_REV := $(INTEGRATOR_REV)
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

# The Julia runtime (optional): EarthSciIntegrator.jl's tools/run_plan.jl, which builds each derived document with
# EarthSciAST.jl's native compiler, runs the same plans. It builds from its own checkouts of the same commits as the
# native pins (EarthSciIntegrator PR #253, the Julia `run_plan --serve`, and EarthSciAST PR #1066, the native
# compiler's fixes the column's documents need, are on both mains). EarthSciASTDiff is DIFF_REV, and the registered
# packages are those of julia/Manifest.toml. JULIA is the julia command; Julia 1.13.3 resolved the manifest.
JULIA ?= julia
JL_AST_URL := https://github.com/EarthSciML/EarthSciAST.git
JL_AST_REV := $(AST_REV)
JL_INTEGRATOR_URL := $(INTEGRATOR_URL)
JL_INTEGRATOR_REV := $(INTEGRATOR_REV)
JL_SRC := $(BUILD)/julia-src
JL_ENV := $(BUILD)/julia-env
JL_DEPOT := $(BUILD)/julia-depot
JL_RUN_PLAN := $(BUILD)/julia_run_plan
JL_RUNS := $(BUILD)/runs-julia

.PHONY: run build build-xla reference cases plan free-wrf-chem free-tolerance reset-wrf-chem reset-tolerance compare \
    compare-xla clean julia-env julia-clean julia-run julia-free-wrf-chem julia-free-tolerance julia-reset-wrf-chem \
    julia-reset-tolerance julia-compare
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
# WRF_COMPILE builds the tree $(1) (the counting build of make count is the same recipe on a second tree). On a clean
# tree the KPP coupler's registry pass runs before the main one has written Registry/io_boilerplate_temporary.inc, so
# KPP's code is not generated; the second pass has it.
define WRF_COMPILE
	cd -P $(1) && printf '32\n0\n' | env $(WRF_ENV) ./configure > configure.log 2>&1
	cd -P $(1) && env $(WRF_ENV) ./compile -j $(JOBS) em_scm_xy > compile.log 2>&1
	cd -P $(1) && test -x main/wrf.exe || env $(WRF_ENV) ./compile -j $(JOBS) em_scm_xy > compile2.log 2>&1
	test -x $(1)/main/wrf.exe && test -x $(1)/main/ideal.exe
endef
$(BUILD)/wrf-build.done: $(WRF)/.pin-$(WRF_REV) $(BUILD)/netcdf/.done
	$(call WRF_COMPILE,$(WRF))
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

# Keep only what the drivers read (extract_forcing.py), check it against the history, then delete the dumps. When
# extract_forcing.py keeps more than an existing forcing holds, the dumps are gone: WRF-Chem runs again.
$(BUILD)/reference.done: $(BUILD)/wrf.done extract_forcing.py
	test -d $(RUN)/dumps || { rm -f $(BUILD)/wrf.done && $(MAKE) $(BUILD)/wrf.done; }
	$(PY) extract_forcing.py $(RUN)/dumps $(WRF)/Registry/registry.chem \
	    $(WRF)/chem/KPP/mechanisms/cbmz_mosaic/cbmz_mosaic_Parameters.f90 $(WRFOUT) $(STEPS) $(FORCING)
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
	$$(PY) first_steps.py $$(CASES)/$(1)/couplings/$(3).run.json $$(CASES)/$(1)/couplings/first.run.json
	cd $$(CASES)/$(1)/couplings && $$(ESM) plan first.run.json --out ../plan-first > ../plan-first.log 2>&1
	touch $$@
endef
$(eval $(call CASE_RULES,wrf-chem,$(RULE_CONFIG),$(RULE_CONFIG)))
$(eval $(call CASE_RULES,tolerance,$(TOL_CONFIG),$(TOL_FIRST_CONFIG)))

# ---------------------------------------------------------------- runs
# A run's steps 1 and 2 use the first-steps plan, the rest the case's plan. msrun.py resumes a run from the steps it
# has already written (end_<step>.npz), so its second call starts at step 3, and a stopped run continues where it
# stopped. free: our end state plus WRF-Chem's between-step increment starts the next step; reset: every step
# starts from WRF-Chem's state. Free runs of both modes carry our own hysteresis water between steps
# (MSRUN_CARRY_HYSW), and the WRF-Chem-rule runs the stored aerosol water too (MSRUN_CARRY_WATER), as WRF-Chem carries
# them in chem. The tolerance mode forms its water from the state.
CARRY_wrf-chem := MSRUN_CARRY_WATER=1 MSRUN_CARRY_HYSW=1
CARRY_tolerance := MSRUN_CARRY_HYSW=1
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

# ---------------------------------------------------------------- the Julia runtime
# The Julia environment: the two pinned sources, EarthSciASTDiff at DIFF_REV, and the registered packages of
# julia/Manifest.toml, in a depot of its own under .build. Instantiating also precompiles.
$(JL_SRC)/EarthSciAST/.pin-$(JL_AST_REV):
	$(FETCH) $(JL_AST_URL) $(JL_AST_REV) $(JL_SRC)/EarthSciAST
$(JL_SRC)/EarthSciIntegrator/.pin-$(JL_INTEGRATOR_REV):
	$(FETCH) $(JL_INTEGRATOR_URL) $(JL_INTEGRATOR_REV) $(JL_SRC)/EarthSciIntegrator
JL_PINS := $(JL_SRC)/EarthSciAST/.pin-$(JL_AST_REV) $(JL_SRC)/EarthSciIntegrator/.pin-$(JL_INTEGRATOR_REV) \
    $(SRC)/EarthSciASTDiff/.pin-$(DIFF_REV)
$(BUILD)/julia-env.done: julia/Project.toml julia/Manifest.toml $(JL_PINS)
	mkdir -p $(JL_ENV) $(JL_DEPOT)
	cp julia/Project.toml julia/Manifest.toml $(JL_ENV)/
	JULIA_DEPOT_PATH=$(JL_DEPOT) $(JULIA) --project=$(JL_ENV) -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
	touch $@
julia-env: $(BUILD)/julia-env.done

$(JL_RUN_PLAN): $(BUILD)/julia-env.done
	printf '#!/bin/sh\nJULIA_DEPOT_PATH=%s exec %s --project=%s -t %s %s --threads %s "$$@"\n' \
	    $(JL_DEPOT) "$(JULIA)" $(JL_ENV) $(THREADS) $(JL_SRC)/EarthSciIntegrator/tools/run_plan.jl $(THREADS) > $@
	chmod +x $@

# The same runs as above, with the Julia runtime, in .build/runs-julia.
define JL_RUN_RULE
$$(JL_RUNS)/$(1)-$(2).done: $$(CASES)/$(2)/plan.done $$(CASES)/$(2)/plan-first.done $$(JL_RUN_PLAN)
	mkdir -p $$(JL_RUNS)/$(1)-$(2)
	cd $$(CASES)/$(2)/couplings && env RUN_PLAN=$$(JL_RUN_PLAN) $$(CARRY_$(2)) $$(PY) -u \
	    $$(VAL)/multistep/msrun.py run $$(CASES)/$(2) $$(CASES)/$(2)/plan-first 1 2 $(1) $$(JL_RUNS)/$(1)-$(2) \
	    >> $$(JL_RUNS)/$(1)-$(2)/log.txt 2>&1
	cd $$(CASES)/$(2)/couplings && env RUN_PLAN=$$(JL_RUN_PLAN) $$(CARRY_$(2)) $$(PY) -u \
	    $$(VAL)/multistep/msrun.py run $$(CASES)/$(2) $$(CASES)/$(2)/plan 1 $$(STEPS) $(1) $$(JL_RUNS)/$(1)-$(2) \
	    >> $$(JL_RUNS)/$(1)-$(2)/log.txt 2>&1
	touch $$@
julia-$(1)-$(2): $$(JL_RUNS)/$(1)-$(2).done
endef
$(foreach m,free reset,$(foreach k,wrf-chem tolerance,$(eval $(call JL_RUN_RULE,$(m),$(k)))))
julia-run: julia-free-wrf-chem julia-reset-wrf-chem

# The Julia runs against WRF-Chem (compare.py, as for the Rust runs) and against the Rust runs (compare_runtimes.py),
# in .build/compare-julia. The WRF-Chem-rule runs of both runtimes are required; the tolerance runs and any partial
# run are included as far as they exist.
julia-compare: $(JL_RUNS)/free-wrf-chem.done $(JL_RUNS)/reset-wrf-chem.done $(RUNS)/free-wrf-chem.done \
    $(RUNS)/reset-wrf-chem.done $(BUILD)/python.done
	$(PY) compare.py $(BUILD) $(JL_RUNS) $(BUILD)/compare-julia
	$(PY) compare_runtimes.py $(JL_RUNS) $(RUNS) $(BUILD)/compare-julia/runtimes.txt

# ---------------------------------------------------------------- the benchmark
# make bench, on one thread: WRF-Chem's own time per column and step for each process this column computes (wrf.exe
# without its JSON dumps, as built and with gaschem_onoff, aerchem_onoff and vertmix_onoff set to 0 in turn), and for
# each runner the load time, the first step and the mean of the later steps of BENCH_STEPS of the reset run in the
# WRF-Chem-rule mode (each step started from WRF-Chem's state, through run_plan --serve), with the ratio to WRF-Chem.
# The table goes to the terminal and to BENCH_OUT/bench.txt, everything behind it to BENCH_OUT/bench.json, and each
# step's end state to BENCH_OUT/<runner>-<mode>/out_<step>.json; `bench.py compare` compares two runs (README,
# "Benchmark").
BENCH_STEPS ?= 200 201 202 203 204
BENCH_RUNNERS ?= rust julia
# The number of tolerance-mode steps (the first of BENCH_STEPS) the Rust runner replays: 0, none, by default, since
# a step takes about 17 minutes.
BENCH_TOLERANCE ?= 0
BENCH_OUT ?= $(BUILD)/bench/out
# Each run times WRF-Chem too, into BENCH_OUT/wrf, so that both are timed on one machine at one time. BENCH_WRF, the
# directory of an earlier such measurement (its wrf.json), reuses it instead.
BENCH_WRF ?=
# A command prefix for wrf.exe, for example WRF_EXEC='apptainer exec <image>' when WRF-Chem was built in a container.
WRF_EXEC ?=
# How many times each WRF-Chem run is made (the four runs in turn, about 3.5 minutes); a step's time is its shortest.
BENCH_WRF_REPEAT ?= 2
# The checkouts the runners are built from. Empty means the example's pins: the Rust runner is then the example's
# run_plan, and the Julia runner runs in the example's julia-env. INTEGRATOR_DIR, AST_DIR and ASTDIFF_DIR set the
# sources of both runners, and JL_INTEGRATOR_DIR, JL_AST_DIR and JL_ASTDIFF_DIR those of the Julia runner alone. A
# repository left empty while another is set is the example's pin of it.
INTEGRATOR_DIR ?=
AST_DIR ?=
ASTDIFF_DIR ?=
# A run_plan already built from INTEGRATOR_DIR, AST_DIR and ASTDIFF_DIR, used as it is instead of building one.
BENCH_RUN_PLAN ?=
JL_INTEGRATOR_DIR ?= $(INTEGRATOR_DIR)
JL_AST_DIR ?= $(AST_DIR)
JL_ASTDIFF_DIR ?= $(ASTDIFF_DIR)
# The recipes run the runners in the case's directory, so every directory given is made absolute here.
BENCH_OUT_DIR := $(abspath $(BENCH_OUT))
BENCH_WRF_DIR := $(abspath $(or $(BENCH_WRF),$(BENCH_OUT_DIR)/wrf))
BENCH_BUILD := $(BUILD)/bench/build
BENCH_REQ := $(BENCH_OUT_DIR)/requests
BENCH_THREADS_ENV := OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
    JULIA_NUM_THREADS=1

# A runner <r> of BENCH_RUNNERS is BENCH_CMD_<r>, a command that speaks run_plan --serve (bench.py adds
# `--serve <plan>`), on one thread; BENCH_DEPS_<r>, what it needs built; and BENCH_REPOS_<r>, the checkouts it is
# built from, recorded with its times. The WebAssembly runner is to be added as one more.
ifeq ($(INTEGRATOR_DIR)$(AST_DIR)$(ASTDIFF_DIR),)
BENCH_RS_INTEGRATOR := $(SRC)/EarthSciIntegrator
BENCH_RS_AST := $(SRC)/EarthSciAST
BENCH_RS_ASTDIFF := $(SRC)/EarthSciASTDiff
BENCH_CMD_rust := $(RUN_PLAN) --threads 1
BENCH_DEPS_rust := $(RUN_PLAN)
else
BENCH_RS_INTEGRATOR := $(abspath $(or $(INTEGRATOR_DIR),$(SRC)/EarthSciIntegrator))
BENCH_RS_AST := $(abspath $(or $(AST_DIR),$(SRC)/EarthSciAST))
BENCH_RS_ASTDIFF := $(abspath $(or $(ASTDIFF_DIR),$(SRC)/EarthSciASTDiff))
ifeq ($(BENCH_RUN_PLAN),)
BENCH_CMD_rust := $(BENCH_BUILD)/rust/target/release/examples/run_plan --threads 1
BENCH_DEPS_rust := bench-build-rust
else
BENCH_CMD_rust := $(abspath $(BENCH_RUN_PLAN)) --threads 1
BENCH_DEPS_rust :=
endif
endif
# The pins of the repositories not given (fetched if missing).
BENCH_RS_PINS := $(if $(INTEGRATOR_DIR),,$(SRC)/EarthSciIntegrator/.pin-$(INTEGRATOR_REV)) \
    $(if $(AST_DIR),,$(SRC)/EarthSciAST/.pin-$(AST_REV)) $(if $(ASTDIFF_DIR),,$(SRC)/EarthSciASTDiff/.pin-$(DIFF_REV))
BENCH_REPOS_rust := EarthSciIntegrator=$(BENCH_RS_INTEGRATOR) EarthSciAST=$(BENCH_RS_AST) \
    EarthSciASTDiff=$(BENCH_RS_ASTDIFF)

ifeq ($(JL_INTEGRATOR_DIR)$(JL_AST_DIR)$(JL_ASTDIFF_DIR),)
BENCH_JL_INTEGRATOR := $(JL_SRC)/EarthSciIntegrator
BENCH_JL_AST := $(JL_SRC)/EarthSciAST
BENCH_JL_ASTDIFF := $(SRC)/EarthSciASTDiff
BENCH_JL_ENV := $(JL_ENV)
BENCH_DEPS_julia := $(BUILD)/julia-env.done
else
BENCH_JL_INTEGRATOR := $(abspath $(or $(JL_INTEGRATOR_DIR),$(JL_SRC)/EarthSciIntegrator))
BENCH_JL_AST := $(abspath $(or $(JL_AST_DIR),$(JL_SRC)/EarthSciAST))
BENCH_JL_ASTDIFF := $(abspath $(or $(JL_ASTDIFF_DIR),$(SRC)/EarthSciASTDiff))
BENCH_JL_ENV := $(BENCH_BUILD)/julia-env
BENCH_DEPS_julia := bench-julia-env
endif
BENCH_JL_PINS := $(if $(JL_INTEGRATOR_DIR),,$(JL_SRC)/EarthSciIntegrator/.pin-$(JL_INTEGRATOR_REV)) \
    $(if $(JL_AST_DIR),,$(JL_SRC)/EarthSciAST/.pin-$(JL_AST_REV)) \
    $(if $(JL_ASTDIFF_DIR),,$(SRC)/EarthSciASTDiff/.pin-$(DIFF_REV))
BENCH_CMD_julia := env JULIA_DEPOT_PATH=$(JL_DEPOT) $(JULIA) --project=$(BENCH_JL_ENV) -t 1 \
    -L $(CURDIR)/julia/bench_threads.jl $(BENCH_JL_INTEGRATOR)/tools/run_plan.jl --threads 1
BENCH_REPOS_julia := EarthSciIntegrator=$(BENCH_JL_INTEGRATOR) EarthSciAST=$(BENCH_JL_AST) \
    EarthSciASTDiff=$(BENCH_JL_ASTDIFF)

BENCH_TOL_STEPS := $(if $(filter-out 0,$(BENCH_TOLERANCE)),$(wordlist 1,$(BENCH_TOLERANCE),$(BENCH_STEPS)))
BENCH_RESULTS := $(foreach r,$(BENCH_RUNNERS),$(BENCH_OUT_DIR)/$(r)-wrf-chem) \
    $(if $(BENCH_TOL_STEPS),$(BENCH_OUT_DIR)/rust-tolerance)
# A runner's rows: serve the requests of mode $(2) through runner $(1).
define BENCH_SERVE
	rm -rf $(BENCH_OUT_DIR)/$(1)-$(2)
	cd $(CASES)/$(2)/couplings && env $(BENCH_THREADS_ENV) $(PY) $(CURDIR)/bench.py serve $(1) $(2) $(CASES)/$(2)/plan \
	    $(BENCH_REQ)/$(2).jsonl $(BENCH_OUT_DIR)/$(1)-$(2) $(addprefix --repo ,$(BENCH_REPOS_$(1))) -- $(BENCH_CMD_$(1))

endef

.PHONY: bench bench-build-rust bench-julia-env
bench: $(BUILD)/wrf.done $(BUILD)/reference.done $(BUILD)/python.done $(CASES)/wrf-chem/plan.done \
    $(if $(BENCH_TOL_STEPS),$(CASES)/tolerance/plan.done) $(foreach r,$(BENCH_RUNNERS),$(BENCH_DEPS_$(r)))
	mkdir -p $(BENCH_OUT_DIR) $(BENCH_REQ)
	$(if $(BENCH_WRF),test -s $(BENCH_WRF_DIR)/wrf.json,$(PY) bench.py wrf $(WRF)/main/wrf.exe $(RUN) $(BENCH_WRF_DIR) \
	    --exec '$(WRF_EXEC)' --repeat $(BENCH_WRF_REPEAT))
	cd $(CASES)/wrf-chem/couplings && env $(CARRY_wrf-chem) $(PY) $(CURDIR)/bench.py requests $(CASES)/wrf-chem \
	    $(BENCH_REQ)/wrf-chem.jsonl $(BENCH_STEPS)
	$(if $(BENCH_TOL_STEPS),cd $(CASES)/tolerance/couplings && env $(CARRY_tolerance) $(PY) $(CURDIR)/bench.py \
	    requests $(CASES)/tolerance $(BENCH_REQ)/tolerance.jsonl $(BENCH_TOL_STEPS))
	$(foreach r,$(BENCH_RUNNERS),$(call BENCH_SERVE,$(r),wrf-chem))
	$(if $(BENCH_TOL_STEPS),$(call BENCH_SERVE,rust,tolerance))
	$(PY) bench.py table $(BENCH_WRF_DIR) $(BENCH_OUT_DIR)/bench $(BENCH_RESULTS)

bench-build-rust: bench-build-run-plan.sh $(BENCH_RS_PINS)
	CARGO_BUILD_JOBS=$(JOBS) ./bench-build-run-plan.sh $(BENCH_BUILD)/rust $(BENCH_RS_INTEGRATOR) $(BENCH_RS_AST) \
	    $(BENCH_RS_ASTDIFF)

bench-julia-env: julia/Project.toml julia/Manifest.toml $(BENCH_JL_PINS) $(BUILD)/python.done
	mkdir -p $(JL_DEPOT)
	$(PY) bench.py julia-env $(BENCH_JL_ENV) julia/Project.toml julia/Manifest.toml \
	    EarthSciAST=$(BENCH_JL_AST)/pkg/EarthSciAST.jl EarthSciASTDiff=$(BENCH_JL_ASTDIFF)/pkg/EarthSciASTDiff.jl \
	    EarthSciIntegrator=$(BENCH_JL_INTEGRATOR)/julia/EarthSciIntegrator.jl
	JULIA_DEPOT_PATH=$(JL_DEPOT) $(JULIA) --project=$(BENCH_JL_ENV) \
	    -e 'using Pkg; Pkg.resolve(); Pkg.instantiate(); Pkg.precompile()'

# ---------------------------------------------------------------- counts of work
# make count, on one thread: how many units of work each process does per column and step in WRF-Chem and in this
# column (the Rust runner of the benchmark, in the WRF-Chem-rule mode), for comparing the two process by process
# (README, "Counts of work"). WRF-Chem's counts come from a second build of the same pin with counters added
# (wrf/count.patch, applied to that tree only: KPP's Rosenbrock statistics, MOSAIC's phase-state, MESA, activity,
# water and ASTEM routines, nucleation, coagulation, section moving, vertical mixing and dry deposition). It writes
# one line per step to the file ESM_COUNT names, and nothing when ESM_COUNT is unset. The counters change no
# result: count checks that the counting build's history has the same bits as the plain build's. Ours come from
# run_plan's ESI_PROFILE=1 report over COUNT_STEPS. The table pairs them with the times per process of a bench run
# (BENCH_WRF, or BENCH_OUT's wrf, when it has a wrf.json).
COUNT_STEPS ?= $(BENCH_STEPS)
# COUNT_PERF=1 also records a sampling profile (perf record) of the plain wrf.exe, which splits WRF-Chem's aerosol
# time among its processes in the table.
COUNT_PERF ?=
# The plan the runner replays (the example's WRF-Chem-rule plan by default; a plan made by another checkout's planner
# when the runner is built from other checkouts, as for make bench). Our counts need a runner whose ESI_PROFILE report
# has counts per schedule node (EarthSciIntegrator PR #296 or later).
COUNT_PLAN ?= $(CASES)/wrf-chem/plan
COUNT_OUT ?= $(BUILD)/count
COUNT_OUT_DIR := $(abspath $(COUNT_OUT))
WRF_COUNT := $(SRC)/WRF-count
WRF_INPUTS := GENPARM.TBL LANDUSE.TBL RRTM_DATA SOILPARM.TBL VEGPARM.TBL force_ideal.nc input_soil input_sounding \
    wrfchemi_00z_d01 wrfchemi_12z_d01 wrfinput_d01 namelist.input

$(WRF_COUNT)/.pin-$(WRF_REV):
	$(FETCH) $(WRF_URL) $(WRF_REV) $(WRF_COUNT) --submodules

$(BUILD)/wrf-count-build.done: $(WRF_COUNT)/.pin-$(WRF_REV) wrf/count.patch $(BUILD)/netcdf/.done
	git -C $(WRF_COUNT) apply --reverse --check $(CURDIR)/wrf/count.patch 2>/dev/null || \
	    git -C $(WRF_COUNT) apply $(CURDIR)/wrf/count.patch
	$(call WRF_COMPILE,$(WRF_COUNT))
	touch $@

.PHONY: count
count: $(BUILD)/wrf.done $(BUILD)/wrf-count-build.done $(BUILD)/reference.done $(BUILD)/python.done \
    $(CASES)/wrf-chem/plan.done $(BENCH_DEPS_rust)
	rm -rf $(COUNT_OUT_DIR)/wrf
	mkdir -p $(COUNT_OUT_DIR)/wrf $(COUNT_OUT_DIR)/requests
	cp $(addprefix $(RUN)/,$(WRF_INPUTS)) $(COUNT_OUT_DIR)/wrf/
	cd $(COUNT_OUT_DIR)/wrf && env -u ESM_DUMP ESM_COUNT=$(COUNT_OUT_DIR)/wrf/counts.jsonl OMP_NUM_THREADS=1 \
	    $(WRF_EXEC) $(WRF_COUNT)/main/wrf.exe > wrf.log 2>&1 || true
	grep -F "SUCCESS COMPLETE WRF" $(COUNT_OUT_DIR)/wrf/wrf.log
	$(PY) count.py same $(WRFOUT) $(COUNT_OUT_DIR)/wrf/$(notdir $(WRFOUT))
	$(if $(COUNT_PERF),rm -rf $(COUNT_OUT_DIR)/perf && mkdir -p $(COUNT_OUT_DIR)/perf && \
	    cp $(addprefix $(RUN)/,$(WRF_INPUTS)) $(COUNT_OUT_DIR)/perf/ && cd $(COUNT_OUT_DIR)/perf && \
	    env -u ESM_DUMP OMP_NUM_THREADS=1 perf record -F 1999 -o perf.data -- $(WRF_EXEC) $(WRF)/main/wrf.exe \
	    > wrf.log 2>&1 || true; perf report -i $(COUNT_OUT_DIR)/perf/perf.data --no-children --sort symbol --stdio \
	    > $(COUNT_OUT_DIR)/perf/perf.txt 2> /dev/null)
	$(PY) count.py summary $(COUNT_OUT_DIR)/wrf/counts.jsonl $(COUNT_OUT_DIR)/wrf-counts.json \
	    --steps $(firstword $(COUNT_STEPS))-$(lastword $(COUNT_STEPS))
	cd $(CASES)/wrf-chem/couplings && env $(CARRY_wrf-chem) $(PY) $(CURDIR)/bench.py requests $(CASES)/wrf-chem \
	    $(COUNT_OUT_DIR)/requests/wrf-chem.jsonl $(COUNT_STEPS)
	cd $(CASES)/wrf-chem/couplings && env $(BENCH_THREADS_ENV) ESI_PROFILE=1 $(PY) $(CURDIR)/bench.py serve rust \
	    wrf-chem $(abspath $(COUNT_PLAN)) $(COUNT_OUT_DIR)/requests/wrf-chem.jsonl $(COUNT_OUT_DIR)/rust-wrf-chem \
	    $(addprefix --repo ,$(BENCH_REPOS_rust)) -- $(BENCH_CMD_rust)
	$(PY) count.py profile $(COUNT_OUT_DIR)/rust-wrf-chem/stderr.txt $(words $(COUNT_STEPS)) \
	    $(COUNT_OUT_DIR)/rust-counts.json
	$(PY) count.py table $(COUNT_OUT_DIR)/wrf-counts.json $(COUNT_OUT_DIR)/rust-counts.json \
	    $(if $(wildcard $(BENCH_WRF_DIR)/wrf.json),--wrf-times $(BENCH_WRF_DIR)/wrf.json) \
	    $(if $(COUNT_PERF),--perf $(COUNT_OUT_DIR)/perf/perf.txt) --out $(COUNT_OUT_DIR)/count.md

# ---------------------------------------------------------------- the cost-accuracy curve
# make curve: the tolerance mode's time per step against the difference of its end state from a tighter reference
# run, at each relative tolerance of CURVE_TOLERANCES of the ASTEM subcycle (the aerosol's gas-particle exchange), with
# the WRF-Chem-rule mode and WRF-Chem as two more points, for the steps CURVE_STEPS of the reset run, with the Rust
# runner of the bench section above (its checkouts: INTEGRATOR_DIR, AST_DIR, ASTDIFF_DIR, BENCH_RUN_PLAN) on one
# thread. Each tolerance gets its own run config, made from the tolerance case's t_newton.run.json by
# set_tolerance_locate.py and set_tolerance_mixing.py exactly as build_case.sh makes TOL_CONFIG, and its own plan, in a
# copy of the tolerance case under .build/curve. The table goes to the terminal and CURVE_OUT/curve.txt, everything
# behind it to CURVE_OUT/curve.json, the figure to CURVE_OUT/curve.png; `bench.py curve-compare` compares two curves
# (README, "Cost-accuracy curve").
CURVE_STEPS ?= 200
CURVE_TOLERANCES ?= 1e-2 1e-3 1e-4 1e-5
# The reference: the tolerance mode at CURVE_REFERENCE_RELTOL, run into CURVE_OUT/reference, or CURVE_REFERENCE, the
# directory of an earlier such run (its out_<step>.json for every step of CURVE_STEPS), used as it is.
CURVE_REFERENCE_RELTOL ?= 1e-7
CURVE_REFERENCE ?=
CURVE_OUT ?= $(BUILD)/curve/out
# A point whose steps each take less than CURVE_REWARM seconds is served twice in one process and timed the second
# time, so that its time leaves out what the runner sets up on first use.
CURVE_REWARM ?= 300
# The planner of the curve's plans, and the directory of WRF-Chem's time per column and step (wrf.json of make bench).
CURVE_ESM ?= $(ESM)
CURVE_WRF ?= $(BENCH_WRF_DIR)
CURVE_DIR := $(BUILD)/curve
CURVE_CASE := $(CURVE_DIR)/case
CURVE_OUT_DIR := $(abspath $(CURVE_OUT))
CURVE_REF_DIR := $(abspath $(or $(CURVE_REFERENCE),$(CURVE_OUT_DIR)/reference))
CURVE_REQ := $(CURVE_OUT_DIR)/requests
CURVE_RELTOLS := $(CURVE_TOLERANCES) $(if $(CURVE_REFERENCE),,$(CURVE_REFERENCE_RELTOL))
CURVE_POINTS := $(addprefix tol-,$(CURVE_TOLERANCES)) rule
.PHONY: curve curve-plans curve-requests curve-reference $(addprefix curve-,$(CURVE_POINTS))

curve: $(addprefix curve-,$(CURVE_POINTS)) $(if $(CURVE_REFERENCE),,curve-reference)
	$(PY) bench.py curve $(CURVE_OUT_DIR)/curve $(CURVE_REF_DIR) $(CURVE_CASE) --wrf $(abspath $(CURVE_WRF)) \
	    $(addprefix $(CURVE_OUT_DIR)/,$(CURVE_POINTS))
curve-plans: $(foreach r,$(CURVE_RELTOLS),$(CURVE_DIR)/plan-$(r).done)

$(CURVE_DIR)/case.done: $(CASES)/tolerance.done
	rm -rf $(CURVE_CASE)
	mkdir -p $(CURVE_CASE)
	cp -R $(addprefix $(CASES)/tolerance/,components couplings lib case_test.json) $(CURVE_CASE)/
	touch $@

# The run config and plan of one relative tolerance; the planner's messages and its time go to plan-<tolerance>.log.
$(CURVE_DIR)/plan-%.done: $(CURVE_DIR)/case.done $(CURVE_ESM) $(ESD_ROOT)/.pin-$(ESD_REV) \
    $(VAL)/run_configs/set_tolerance_locate.py $(VAL)/run_configs/set_tolerance_mixing.py
	rm -rf $(CURVE_DIR)/plan-$*
	cd $(CURVE_CASE)/couplings && $(PY) $(VAL)/run_configs/set_tolerance_locate.py t_newton.run.json \
	    t_curve_$*.run.json --reltol $* --locate
	cd $(CURVE_CASE)/couplings && $(PY) $(VAL)/run_configs/set_tolerance_mixing.py t_curve_$*.run.json \
	    t_curve_$*.run.json
	cd $(CURVE_CASE)/couplings && $(CURVE_ESM) plan t_curve_$*.run.json --out $(CURVE_DIR)/plan-$* \
	    > $(CURVE_DIR)/plan-$*.log 2>&1
	touch $@

curve-requests: $(BUILD)/reference.done $(BUILD)/python.done $(CURVE_DIR)/case.done $(CASES)/wrf-chem.done
	mkdir -p $(CURVE_REQ)
	cd $(CURVE_CASE)/couplings && env $(CARRY_tolerance) $(PY) $(CURDIR)/bench.py requests $(CURVE_CASE) \
	    $(CURVE_REQ)/tolerance.jsonl $(CURVE_STEPS)
	cd $(CASES)/wrf-chem/couplings && env $(CARRY_wrf-chem) $(PY) $(CURDIR)/bench.py requests $(CASES)/wrf-chem \
	    $(CURVE_REQ)/wrf-chem.jsonl $(CURVE_STEPS)

# One point: serve the requests of $(4) with plan $(3) in the couplings directory $(2) into CURVE_OUT/$(1), with the
# runner's counts (ESI_PROFILE). A point whose result.json is of the same runner, plan and requests is not run again,
# so the points can run as separate jobs (make curve-plans first) and make curve then only writes the table.
define CURVE_POINT
curve-$(1): $(5) curve-requests $$(BENCH_DEPS_rust)
	cd $(2) && env $$(BENCH_THREADS_ENV) $$(PY) $$(CURDIR)/bench.py serve rust $(6) $(3) $$(CURVE_REQ)/$(4).jsonl \
	    $$(CURVE_OUT_DIR)/$(1) --profile --reuse --rewarm $$(CURVE_REWARM) $$(addprefix --repo ,$$(BENCH_REPOS_rust)) \
	    -- $$(BENCH_CMD_rust)
endef
$(foreach r,$(CURVE_TOLERANCES),$(eval $(call CURVE_POINT,tol-$(r),$(CURVE_CASE)/couplings,$(CURVE_DIR)/plan-$(r),$(strip \
    )tolerance,$(CURVE_DIR)/plan-$(r).done,tolerance-$(r))))
$(eval $(call CURVE_POINT,rule,$(CASES)/wrf-chem/couplings,$(CASES)/wrf-chem/plan,wrf-chem,$(strip \
    )$(CASES)/wrf-chem/plan.done,wrf-chem))
$(eval $(call CURVE_POINT,reference,$(CURVE_CASE)/couplings,$(CURVE_DIR)/plan-$(CURVE_REFERENCE_RELTOL),$(strip \
    )tolerance,$(CURVE_DIR)/plan-$(CURVE_REFERENCE_RELTOL).done,tolerance-$(CURVE_REFERENCE_RELTOL)))

clean:
	rm -rf -- "$(CURDIR)/.build"

# The Julia sources, environment and depot only, after a change of JL_AST_REV or JL_INTEGRATOR_REV.
julia-clean:
	rm -rf -- $(JL_SRC) $(JL_ENV) $(JL_DEPOT) $(BUILD)/julia-env.done $(JL_RUN_PLAN)
