# Serial, two-hour WSM6 quarter-circle shear supercell.
.DEFAULT_GOAL := run
.DELETE_ON_ERROR:
SHELL := /bin/sh
ROOT := $(abspath ../..)
BUILD := $(CURDIR)/.build
SRC := $(BUILD)/src
WRF := $(SRC)/WRF
CASE := $(BUILD)/case
NML := $(BUILD)/wrf-run/namelist.input
WRFINPUT := $(BUILD)/wrf-run/wrfinput_d01
PY := $(BUILD)/venv/bin/python
ESM := $(BUILD)/target/release/esm
SRC_XLA := $(BUILD)/src-xla
ESM_XLA := $(BUILD)/target-xla/release/esm
XLA_EXT := $(BUILD)/xla/xla_extension-0.10.0-cpu/xla_extension
MODEL := eqweather_wsm6_ideal_split_open
CONFIG := $(CASE)/couplings/$(MODEL).run.json
JOBS ?= 2

export ESD_ROOT := $(SRC)/EarthSciDiscretizations
export OMP_NUM_THREADS := 1
export OPENBLAS_NUM_THREADS := 1
export RAYON_NUM_THREADS := 1
# Keep XLA's CPU backend on one thread as well.
export XLA_FLAGS := --xla_cpu_multi_thread_eigen=false

# These are commits on main. The discretization pin matches the original sweep.
AST_REV := cec353ecf97f67ecd921df7da6dbc65363f1cdb2
DIFF_REV := 7784a7010737ae018e8708985d73f08270b8c458
INTEGRATOR_REV := bc295750ce4da616ffa096c6b8998976eb563964
ESD_REV := 725491f34f2b7f79a90123bb5a83a542439f7a96
WRF_REV := 06d4240ae989cc3e50af412bb472df3d9048783c

# The XLA build (make run-xla). These are commits on branches of the
# ctessum-claude forks that are not yet on main: EarthSciAST xla-host-copy (the
# XLA right-hand side, `esm run --compiler` and the XLA performance work,
# EarthSciML/EarthSciAST #905, #906 and their follow-up; the fork is still
# named EarthSciSerialization), EarthSciIntegrator xla-storm-combined (the
# compiler choice at load time, the evaluation profile and the whole-block
# layout copies of EarthSciML/EarthSciIntegrator #201, plus the linearized
# acoustic step of D199), and EarthSciDiscretizations sedimentation-step-scan
# (main plus the O(N) WSM6 fall distance, EarthSciML/EarthSciDiscretizations
# #88; the fork is named EarthSciDiscretizations.jl). The XLA plan uses its
# own discretization checkout, so the tape run above keeps the original pin.
AST_XLA_URL := https://github.com/ctessum-claude/EarthSciSerialization.git
AST_XLA_REV := 04833b86b308eeddba8b7f4734667a771ed1d664
DIFF_XLA_REV := 13213129fe5f0feab8c58b3b60d8e00520203278
INTEGRATOR_XLA_URL := https://github.com/ctessum-claude/EarthSciIntegrator.git
INTEGRATOR_XLA_REV := fc3b6085c10d3ca7d86f3f882bee989e9ee73ede
ESD_XLA_URL := https://github.com/ctessum-claude/EarthSciDiscretizations.jl.git
ESD_XLA_REV := 2ecea9e3891a4a46c842dfbee5aecf1f89cdf6aa
ESD_XLA_ROOT := $(SRC_XLA)/EarthSciDiscretizations
# The XLA run takes WRF's linearized vertically implicit acoustic step
# (EarthSciIntegrator D199): one linear solve per substep, as advance_w does,
# instead of Newton iterations to convergence.
CONFIG_XLA := $(CASE)/couplings/$(MODEL).xla.run.json

.PHONY: run plan inputs build reference compare build-xla plan-xla run-xla compare-xla clean
run: $(BUILD)/run.done
plan: $(BUILD)/plan.done
inputs: $(BUILD)/inputs.done
build: $(ESM)
reference: $(BUILD)/wrf.done
compare: $(BUILD)/esm.nc $(BUILD)/wrf.nc
	$(PY) $(ROOT)/tools/storm_to_cf.py compare $(BUILD)/esm.nc $(BUILD)/wrf.nc
build-xla: $(ESM_XLA)
plan-xla: $(BUILD)/plan-xla.done
run-xla: $(BUILD)/run-xla.done
compare-xla: $(BUILD)/esm-xla.nc $(BUILD)/wrf.nc
	$(PY) $(ROOT)/tools/storm_to_cf.py compare $(BUILD)/esm-xla.nc $(BUILD)/wrf.nc

# The tape and XLA runs both write the plan's output store. Run them one at a time.
.NOTPARALLEL: $(BUILD)/run.done $(BUILD)/run-xla.done

$(SRC)/EarthSciAST/.pin-$(AST_REV):
	./fetch.sh https://github.com/EarthSciML/EarthSciAST.git $(AST_REV) $(SRC)/EarthSciAST
$(SRC)/EarthSciASTDiff/.pin-$(DIFF_REV):
	./fetch.sh https://github.com/EarthSciML/EarthSciASTDiff.git $(DIFF_REV) $(SRC)/EarthSciASTDiff
$(SRC)/EarthSciIntegrator/.pin-$(INTEGRATOR_REV):
	./fetch.sh https://github.com/EarthSciML/EarthSciIntegrator.git $(INTEGRATOR_REV) $(SRC)/EarthSciIntegrator
$(ESD_ROOT)/.pin-$(ESD_REV):
	./fetch.sh https://github.com/EarthSciML/EarthSciDiscretizations.git $(ESD_REV) $(ESD_ROOT)
$(WRF)/.pin-$(WRF_REV):
	./fetch.sh https://github.com/wrf-model/WRF.git $(WRF_REV) $(WRF) --submodules
$(SRC_XLA)/EarthSciAST/.pin-$(AST_XLA_REV):
	./fetch.sh $(AST_XLA_URL) $(AST_XLA_REV) $(SRC_XLA)/EarthSciAST
$(SRC_XLA)/EarthSciASTDiff/.pin-$(DIFF_XLA_REV):
	./fetch.sh https://github.com/EarthSciML/EarthSciASTDiff.git $(DIFF_XLA_REV) $(SRC_XLA)/EarthSciASTDiff
$(SRC_XLA)/EarthSciIntegrator/.pin-$(INTEGRATOR_XLA_REV):
	./fetch.sh $(INTEGRATOR_XLA_URL) $(INTEGRATOR_XLA_REV) $(SRC_XLA)/EarthSciIntegrator
$(ESD_XLA_ROOT)/.pin-$(ESD_XLA_REV):
	./fetch.sh $(ESD_XLA_URL) $(ESD_XLA_REV) $(ESD_XLA_ROOT)

$(ESM): build-cli.sh cli-cargo-lock.patch $(addprefix $(SRC)/,EarthSciAST/.pin-$(AST_REV) EarthSciASTDiff/.pin-$(DIFF_REV) EarthSciIntegrator/.pin-$(INTEGRATOR_REV))
	CARGO_BUILD_JOBS=$(JOBS) ./build-cli.sh $(BUILD)

# The prebuilt XLA CPU library, checksum-verified by EarthSciAST's own script.
$(XLA_EXT)/.done: $(SRC_XLA)/EarthSciAST/.pin-$(AST_XLA_REV)
	$(SRC_XLA)/EarthSciAST/scripts/fetch-xla-extension.sh --variant cpu --dest $(BUILD)/xla
	touch $@

$(ESM_XLA): build-cli.sh cli-xla-cargo-lock.patch $(XLA_EXT)/.done $(addprefix $(SRC_XLA)/,EarthSciAST/.pin-$(AST_XLA_REV) \
    EarthSciASTDiff/.pin-$(DIFF_XLA_REV) EarthSciIntegrator/.pin-$(INTEGRATOR_XLA_REV))
	CARGO_BUILD_JOBS=$(JOBS) XLA_EXTENSION_DIR=$(XLA_EXT) ./build-cli.sh $(BUILD) xla

$(BUILD)/python.done: requirements.txt
	python3 -m venv $(BUILD)/venv
	$(PY) -m pip install -r requirements.txt
	touch $@

$(BUILD)/wrf-build.done: $(WRF)/.pin-$(WRF_REV)
	cd -P $(WRF) && ./configure_new -p GNU -x -- -DWRF_CORE=ARW -DWRF_CASE=EM_QUARTER_SS \
	    -DWRF_NESTING=NONE -DUSE_DOUBLE=ON -DUSE_MPI=OFF -DUSE_OPENMP=OFF \
	    -DnetCDF-Fortran_LIBRARY="$$(gfortran -print-file-name=libnetcdff.so)"
	cmake --build $(WRF)/_build --parallel $(JOBS) --target ideal wrf
	touch $@

$(NML): namelist.input
	mkdir -p $(@D)
	cp $< $@

$(WRFINPUT): $(NML) $(BUILD)/wrf-build.done
	ln -sf $(WRF)/test/em_quarter_ss/input_sounding $(@D)/input_sounding
	cd $(@D) && $(WRF)/_build/main/ideal > ideal.log 2>&1
	grep -F "SUCCESS COMPLETE IDEAL INIT" $(@D)/ideal.log
	test -s $@

MODEL_FILES := $(shell find $(ROOT)/couplings/lib $(ROOT)/components/atmospheric_dynamics/wrf_arw_3d \
    $(ROOT)/components/atmospheric_dynamics/wsm6 $(ROOT)/lib -name '*.esm')
$(BUILD)/inputs.done: prepare_case.py $(WRFINPUT) $(BUILD)/python.done $(ROOT)/tools/split_run_case.py \
    $(ROOT)/couplings/$(MODEL).esm $(ROOT)/couplings/$(MODEL).run.json $(MODEL_FILES)
	$(PY) prepare_case.py $(WRFINPUT) $(NML) $(CASE)
	touch $@

$(BUILD)/plan.done: $(BUILD)/inputs.done $(ESM) $(ESD_ROOT)/.pin-$(ESD_REV)
	$(ESM) plan $(CONFIG) --out $(BUILD)/plan
	touch $@

$(BUILD)/run.done: $(BUILD)/plan.done
	rm -rf $(BUILD)/out.zarr
	$(ESM) run $(BUILD)/plan
	touch $@

# The same case with every operator's right-hand side compiled by XLA, planned
# by the XLA build's own planner. The plan names out.zarr as its output, so the
# run replaces the tape run's output (and its marker) and moves the result to
# out-xla.zarr.
$(CONFIG_XLA): $(BUILD)/inputs.done
	$(PY) -c 'import json, sys; c = json.load(open(sys.argv[1])); \
	    [n["split_explicit"]["fast_alg"]["forward_backward"].update(implicit_solve="linearized") \
	     for n in c["schedule"]["sequence"] if "split_explicit" in n]; \
	    json.dump(c, open(sys.argv[2], "w"), indent=2)' $(CONFIG) $@

$(BUILD)/plan-xla.done: $(CONFIG_XLA) $(ESM_XLA) $(ESD_XLA_ROOT)/.pin-$(ESD_XLA_REV)
	ESD_ROOT=$(ESD_XLA_ROOT) $(ESM_XLA) plan $(CONFIG_XLA) --out $(BUILD)/plan-xla
	touch $@

$(BUILD)/run-xla.done: $(BUILD)/plan-xla.done
	rm -rf $(BUILD)/run.done $(BUILD)/out.zarr $(BUILD)/out-xla.zarr
	$(ESM_XLA) run $(BUILD)/plan-xla --compiler xla
	mv $(BUILD)/out.zarr $(BUILD)/out-xla.zarr
	touch $@

$(BUILD)/wrf.done: $(WRFINPUT)
	cd $(BUILD)/wrf-run && $(WRF)/_build/main/wrf > wrf.log 2>&1
	grep -F "SUCCESS COMPLETE WRF" $(BUILD)/wrf-run/wrf.log
	touch $@

$(BUILD)/esm.nc: $(BUILD)/run.done $(ROOT)/tools/storm_to_cf.py
	$(PY) $(ROOT)/tools/storm_to_cf.py esm $(BUILD)/out.zarr $(CASE) $@

$(BUILD)/esm-xla.nc: $(BUILD)/run-xla.done $(ROOT)/tools/storm_to_cf.py
	$(PY) $(ROOT)/tools/storm_to_cf.py esm $(BUILD)/out-xla.zarr $(CASE) $@

$(BUILD)/wrf.nc: $(BUILD)/wrf.done $(BUILD)/python.done $(ROOT)/tools/storm_to_cf.py
	$(PY) $(ROOT)/tools/storm_to_cf.py wrf "$(BUILD)/wrf-run/wrfout_d01_0001-01-01_00:00:00" $@

clean:
	rm -rf -- "$(CURDIR)/.build"
