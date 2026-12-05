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
MODEL := eqweather_wsm6_ideal_split_open
CONFIG := $(CASE)/couplings/$(MODEL).run.json
JOBS ?= 2

export ESD_ROOT := $(SRC)/EarthSciDiscretizations
export OMP_NUM_THREADS := 1
export OPENBLAS_NUM_THREADS := 1
export RAYON_NUM_THREADS := 1

# These are commits on main. The discretization pin matches the original sweep.
AST_REV := cec353ecf97f67ecd921df7da6dbc65363f1cdb2
DIFF_REV := 7784a7010737ae018e8708985d73f08270b8c458
INTEGRATOR_REV := bc295750ce4da616ffa096c6b8998976eb563964
ESD_REV := 725491f34f2b7f79a90123bb5a83a542439f7a96
WRF_REV := 06d4240ae989cc3e50af412bb472df3d9048783c

.PHONY: run plan inputs build reference compare clean
run: $(BUILD)/run.done
plan: $(BUILD)/plan.done
inputs: $(BUILD)/inputs.done
build: $(ESM)
reference: $(BUILD)/wrf.done
compare: $(BUILD)/esm.nc $(BUILD)/wrf.nc
	$(PY) $(ROOT)/tools/storm_to_cf.py compare $(BUILD)/esm.nc $(BUILD)/wrf.nc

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

$(ESM): build-cli.sh cli-cargo-lock.patch $(addprefix $(SRC)/,EarthSciAST/.pin-$(AST_REV) EarthSciASTDiff/.pin-$(DIFF_REV) EarthSciIntegrator/.pin-$(INTEGRATOR_REV))
	CARGO_BUILD_JOBS=$(JOBS) ./build-cli.sh $(BUILD)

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

$(BUILD)/wrf.done: $(WRFINPUT)
	cd $(BUILD)/wrf-run && $(WRF)/_build/main/wrf > wrf.log 2>&1
	grep -F "SUCCESS COMPLETE WRF" $(BUILD)/wrf-run/wrf.log
	touch $@

$(BUILD)/esm.nc: $(BUILD)/run.done $(ROOT)/tools/storm_to_cf.py
	$(PY) $(ROOT)/tools/storm_to_cf.py esm $(BUILD)/out.zarr $(CASE) $@

$(BUILD)/wrf.nc: $(BUILD)/wrf.done $(BUILD)/python.done $(ROOT)/tools/storm_to_cf.py
	$(PY) $(ROOT)/tools/storm_to_cf.py wrf "$(BUILD)/wrf-run/wrfout_d01_0001-01-01_00:00:00" $@

clean:
	rm -rf -- "$(CURDIR)/.build"
