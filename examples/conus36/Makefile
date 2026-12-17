# Serial, real-data CONUS 36 km run from ERA5 (2012-06-25 00 UTC) with EqWeFiC's full-physics coupling (stage S5:
# split-explicit ARW dynamics with WRF's lateral boundaries, WSM6, New Tiedtke, Dudhia, RRTM, YSU, sfclayrev, Noah
# and GWDO), against serial WRF from the same wrfinput and wrfbdy.
.DEFAULT_GOAL := run
.DELETE_ON_ERROR:
SHELL := /bin/sh
ROOT := $(abspath ../..)
BUILD ?= $(CURDIR)/.build
SRC := $(BUILD)/src
WRF := $(SRC)/WRF
WPS := $(SRC)/WPS
DATA := $(BUILD)/data
GEOG := $(DATA)/WPS_GEOG
ERA5 := $(DATA)/era5
PY := $(BUILD)/venv/bin/python
ESM := $(BUILD)/target/release/esm
SRC_XLA := $(BUILD)/src-xla
ESM_XLA := $(BUILD)/target-xla/release/esm
# The prebuilt XLA CPU library (elixir-nx/xla), the version EarthSciAST's fetch script installs, with its checksum.
# 0.11.0 needs the atan fix in AST_XLA_REV below: its CPU backend returns wrong atan values (openxla/xla#49479).
XLA_EXT_VERSION := 0.11.0
XLA_EXT_SHA256 := f58a65af94e7058a82af7783b657dd4c0b29dc710cb5b8e8e6a0c1dc8f5d3f39
XLA_EXT_URL := https://github.com/elixir-nx/xla/releases/download/v$(XLA_EXT_VERSION)/xla_extension-$(XLA_EXT_VERSION)-x86_64-linux-gnu-cpu.tar.gz
XLA_EXT := $(BUILD)/xla/xla_extension-$(XLA_EXT_VERSION)-cpu/xla_extension
MODEL := eqweather_real_cu_conus36
JOBS ?= 2
PYTHON3 ?= python3

# The forecast length in minutes, for both models: 180 (3 h) by default, 1440 for the 24 h run. History is written
# every step (180 s) up to 3 h and hourly beyond, in WRF and in the EqWeFiC output used by `make compare`.
RUN_MINUTES ?= 180
HISTORY_S ?= $(shell [ $(RUN_MINUTES) -le 180 ] && echo 180 || echo 3600)
TAG := $(RUN_MINUTES)min
CASE := $(BUILD)/case-$(TAG)
PLAN := $(BUILD)/plan-$(TAG)
OUT := $(BUILD)/out-$(TAG)
REF := $(BUILD)/wrf-$(TAG)
COMPARE := $(BUILD)/compare-$(TAG)
STORE := $(OUT)/$(if $(filter 180,$(HISTORY_S)),out_steps.zarr,out_hourly.zarr)
# The XLA run (make run-xla) integrates the same case and plan with every operator's right-hand side compiled by
# XLA, into its own plan copy, output and comparison.
PLAN_XLA := $(BUILD)/plan-xla-$(TAG)
OUT_XLA := $(BUILD)/out-xla-$(TAG)
COMPARE_XLA := $(BUILD)/compare-xla-$(TAG)
STORE_XLA := $(OUT_XLA)/$(notdir $(STORE))

# WRF's initial and boundary files (real.exe) and its history at the initial time (wrf.exe, one step).
REAL := $(BUILD)/real
WRFINPUT := $(REAL)/wrfinput_d01
WRFBDY := $(REAL)/wrfbdy_d01
INIT := $(BUILD)/wrf-init
WRFOUT0 := $(INIT)/wrfout_d01_2012-06-25_00:00:00

export ESD_ROOT := $(SRC)/EarthSciDiscretizations
export OMP_NUM_THREADS := 1
export OPENBLAS_NUM_THREADS := 1
export RAYON_NUM_THREADS := 1
# Keep XLA's CPU backend on one thread as well.
export XLA_FLAGS := --xla_cpu_multi_thread_eigen=false

# These are commits on main. AST_REV includes EarthSciAST #1053 (fdfe32d0d, shared subtrees when stacking a
# recurrence group) and #1058 (adb93f1a2, taped right-hand sides tiled by column); INTEGRATOR_REV includes
# EarthSciIntegrator #244 (0f28367f, pattern linearity through a recurrence group). ESD_REV is the commit the
# committed S5 runs used (EarthSciDiscretizations #88, the O(N) WSM6 fall distance).
AST_REV := a0962e812caf9e7b5d90d2c27fc093c2f242f15f
DIFF_REV := 371f13f528d038b166f5879e550f8fd38f13085c
INTEGRATOR_REV := d3118ca7bc8877092ec996ed52b6697269684b8f
ESD_REV := 2ecea9e3891a4a46c842dfbee5aecf1f89cdf6aa
# The XLA build: EarthSciAST AST_REV plus the XLA lowering of recurrence sweeps (EarthSciML/EarthSciAST #1067), without
# which the surface layer's secant iteration is refused under --compiler xla, and the atan fix of EarthSciAST #1072,
# without which xla_extension 0.11.0 makes the surface layer's stability function NaN. Branch xla-sweep-atan of the
# ctessum-claude fork, which is still named EarthSciSerialization. EarthSciASTDiff and EarthSciIntegrator are the pins
# above.
AST_XLA_URL := https://github.com/ctessum-claude/EarthSciSerialization.git
AST_XLA_REV := 455e3f04ab104079316027c5ff77bf8afe83aad9
# WRF v4.8.0, WPS v4.7.0 (which carries util/compute_gwdo.py) and NCAR's era5_to_int.
WRF_REV := 06d4240ae989cc3e50af412bb472df3d9048783c
WPS_REV := 5feccecd63384381b6942371c7a837f66e4ccb84
ERA5_TO_INT_REV := 751a0a26b2cb2857c3d9d99ebb7a414a9ee6689d
ERA5_URL := https://nsf-ncar-era5.s3.amazonaws.com
GEOG_URL := https://www2.mmm.ucar.edu/wrf/src/wps_files

FETCH := $(ROOT)/examples/thunderstorm/fetch.sh

.PHONY: run plan inputs case build reference compare data clean build-xla plan-xla run-xla compare-xla
run: $(OUT)/run.done
plan: $(PLAN)/plan.done
inputs: $(WRFINPUT) $(INIT)/init.done
case: $(CASE)/case.done
build: $(ESM) $(BUILD)/wrf-build.done $(BUILD)/wps-build.done
data: $(GEOG)/.done $(ERA5)/.done
reference: $(REF)/wrf.done
compare: $(OUT)/run.done $(REF)/wrf.done $(BUILD)/python.done
	mkdir -p $(COMPARE)
	$(PY) $(ROOT)/tools/compare_real_run.py $(STORE) $(WRFINPUT) $(REF) --md $(COMPARE)/fields.md \
	    --classes $(COMPARE)/thm_by_land_class.md
	$(PY) $(ROOT)/tools/compare_real_surface.py $(STORE) $(REF) --md $(COMPARE)/surface.md
build-xla: $(ESM_XLA)
plan-xla: $(PLAN_XLA)/plan.done
run-xla: $(OUT_XLA)/run.done
compare-xla: $(OUT_XLA)/run.done $(REF)/wrf.done $(BUILD)/python.done
	mkdir -p $(COMPARE_XLA)
	$(PY) $(ROOT)/tools/compare_real_run.py $(STORE_XLA) $(WRFINPUT) $(REF) --md $(COMPARE_XLA)/fields.md \
	    --classes $(COMPARE_XLA)/thm_by_land_class.md
	$(PY) $(ROOT)/tools/compare_real_surface.py $(STORE_XLA) $(REF) --md $(COMPARE_XLA)/surface.md

# ---------------------------------------------------------------- sources and builds
$(SRC)/EarthSciAST/.pin-$(AST_REV):
	$(FETCH) https://github.com/EarthSciML/EarthSciAST.git $(AST_REV) $(SRC)/EarthSciAST
$(SRC)/EarthSciASTDiff/.pin-$(DIFF_REV):
	$(FETCH) https://github.com/EarthSciML/EarthSciASTDiff.git $(DIFF_REV) $(SRC)/EarthSciASTDiff
$(SRC)/EarthSciIntegrator/.pin-$(INTEGRATOR_REV):
	$(FETCH) https://github.com/EarthSciML/EarthSciIntegrator.git $(INTEGRATOR_REV) $(SRC)/EarthSciIntegrator
$(ESD_ROOT)/.pin-$(ESD_REV):
	$(FETCH) https://github.com/EarthSciML/EarthSciDiscretizations.git $(ESD_REV) $(ESD_ROOT)
$(WRF)/.pin-$(WRF_REV):
	$(FETCH) https://github.com/wrf-model/WRF.git $(WRF_REV) $(WRF) --submodules
$(WPS)/.pin-$(WPS_REV):
	$(FETCH) https://github.com/wrf-model/WPS.git $(WPS_REV) $(WPS)
$(SRC)/era5_to_int/.pin-$(ERA5_TO_INT_REV):
	$(FETCH) https://github.com/NCAR/era5_to_int.git $(ERA5_TO_INT_REV) $(SRC)/era5_to_int

$(SRC_XLA)/EarthSciAST/.pin-$(AST_XLA_REV):
	$(FETCH) $(AST_XLA_URL) $(AST_XLA_REV) $(SRC_XLA)/EarthSciAST

$(ESM): build-cli.sh cli-cargo-lock.patch $(addprefix $(SRC)/,EarthSciAST/.pin-$(AST_REV) EarthSciASTDiff/.pin-$(DIFF_REV) EarthSciIntegrator/.pin-$(INTEGRATOR_REV))
	CARGO_BUILD_JOBS=$(JOBS) ./build-cli.sh $(BUILD)

# The prebuilt XLA CPU library, checksum-verified.
$(XLA_EXT)/.done:
	mkdir -p $(BUILD)/xla/download $(BUILD)/xla/xla_extension-$(XLA_EXT_VERSION)-cpu
	curl --fail --location --silent --show-error --output $(BUILD)/xla/download/xla_extension-$(XLA_EXT_VERSION)-cpu.tar.gz $(XLA_EXT_URL)
	echo "$(XLA_EXT_SHA256)  $(BUILD)/xla/download/xla_extension-$(XLA_EXT_VERSION)-cpu.tar.gz" | sha256sum --check
	tar -xzf $(BUILD)/xla/download/xla_extension-$(XLA_EXT_VERSION)-cpu.tar.gz -C $(BUILD)/xla/xla_extension-$(XLA_EXT_VERSION)-cpu
	touch $@

$(ESM_XLA): build-cli-xla.sh cli-cargo-lock.patch $(XLA_EXT)/.done $(SRC_XLA)/EarthSciAST/.pin-$(AST_XLA_REV) \
    $(addprefix $(SRC)/,EarthSciASTDiff/.pin-$(DIFF_REV) EarthSciIntegrator/.pin-$(INTEGRATOR_REV))
	CARGO_BUILD_JOBS=$(JOBS) XLA_EXTENSION_DIR=$(XLA_EXT) ./build-cli-xla.sh $(BUILD)

$(BUILD)/python.done: requirements.txt
	$(PYTHON3) -m venv $(BUILD)/venv
	$(PY) -m pip install -r requirements.txt
	touch $@

# Serial double-precision em_real with the two consistency changes of the reference (wrf-consistency.patch) and a
# wider I/O message buffer the CMake build needs (wrf-cmake-msg.patch). The install tree is what WPS links against.
WRF_PATCHES := wrf-consistency.patch wrf-cmake-msg.patch
$(BUILD)/wrf-build.done: $(WRF)/.pin-$(WRF_REV) $(WRF_PATCHES)
	for p in $(WRF_PATCHES); do \
	    git -C $(WRF) apply --reverse --check $(CURDIR)/$$p 2>/dev/null || git -C $(WRF) apply $(CURDIR)/$$p || exit 1; \
	done
	cd -P $(WRF) && ./configure_new -p GNU -x -- -DWRF_CORE=ARW -DWRF_CASE=EM_REAL \
	    -DWRF_NESTING=NONE -DUSE_DOUBLE=ON -DUSE_MPI=OFF -DUSE_OPENMP=OFF \
	    -DnetCDF-Fortran_LIBRARY="$$(gfortran -print-file-name=libnetcdff.so)"
	cmake --build $(WRF)/_build --parallel $(JOBS)
	cmake --install $(WRF)/_build
	touch $@

# geogrid and metgrid, serial. WPS's CMake configuration requires JasPer 1.900 for ungrib, which Ubuntu no longer
# packages, so it builds WPS's bundled copy; ungrib itself is not needed (era5_to_int writes the intermediate files)
# and is not built.
$(BUILD)/wps-build.done: $(WPS)/.pin-$(WPS_REV) $(BUILD)/wrf-build.done
	cd -P $(WPS) && ./configure_new -p gfortran -x -- -DWRF_ROOT=$(WRF)/install -DBUILD_EXTERNALS=ON \
	    -DUSE_MPI=OFF -DUSE_OPENMP=OFF -DnetCDF-Fortran_LIBRARY="$$(gfortran -print-file-name=libnetcdff.so)"
	cmake --build $(WPS)/_build --parallel $(JOBS) --target geogrid metgrid
	touch $@

# ---------------------------------------------------------------- input data
$(GEOG)/.done: wps/geog.sha256 wps/fetch-data.sh
	wps/fetch-data.sh wps/geog.sha256 $(GEOG_URL) $(DATA)
	tar -xzf $(DATA)/geog_high_res_mandatory.tar.gz -C $(DATA) --exclude='._*'
	touch $@

$(ERA5)/.done: wps/era5.sha256 wps/fetch-data.sh
	wps/fetch-data.sh wps/era5.sha256 $(ERA5_URL) $(ERA5)
	touch $@

# ---------------------------------------------------------------- WPS and real.exe
# geogrid holds a dataset's full path in 128 characters, so the namelist names the geography through a link in the
# run directory.
WPSRUN := $(BUILD)/wps
$(WPSRUN)/namelist.wps: wps/namelist.wps
	mkdir -p $(WPSRUN)/geogrid $(WPSRUN)/metgrid
	ln -sfn $(GEOG) $(WPSRUN)/WPS_GEOG
	cp $< $@

# geogrid, then the orography statistics GWDO needs (CON, VAR, OA1-4, OL1-4 and ELVMAX) recomputed from the 30"
# GMTED2010 terrain by WPS's util/compute_gwdo.py. Without ELVMAX, real.exe leaves it at 0 and GWDO never acts
# (FORTRAN_BUGS B17). compute_gwdo.py's SourceData.py imports cartopy without using it; an empty module stands in.
$(WPSRUN)/geo_em.d01.nc: $(WPSRUN)/namelist.wps $(BUILD)/wps-build.done $(GEOG)/.done $(BUILD)/python.done
	cp $(WPS)/geogrid/GEOGRID.TBL.ARW $(WPSRUN)/geogrid/GEOGRID.TBL
	rm -f $@ $(WPSRUN)/geo_em.d01.pre_gwdo.nc
	cd $(WPSRUN) && $(WPS)/_build/geogrid/geogrid > geogrid.out 2>&1
	grep -F "Successful completion of geogrid" $(WPSRUN)/geogrid.out
	cp $@ $(WPSRUN)/geo_em.d01.pre_gwdo.nc
	mkdir -p $(WPSRUN)/stub && touch $(WPSRUN)/stub/cartopy.py
	cd $(WPSRUN) && PYTHONPATH=$(WPS)/util:$(WPSRUN)/stub $(PY) $(WPS)/util/compute_gwdo.py -hp > compute_gwdo.out 2>&1

# ERA5 pressure-level and surface fields to WPS intermediate files every 3 hours (era5_to_int -i, with the patch
# that reads surface pressure and the surface geopotential from the 0.25 degree files of the same bucket), then
# metgrid with the stock METGRID.TBL.ARW.
$(WPSRUN)/met.done: $(WPSRUN)/geo_em.d01.nc $(ERA5)/.done $(SRC)/era5_to_int/.pin-$(ERA5_TO_INT_REV) wps/era5_to_int.patch
	git -C $(SRC)/era5_to_int apply --reverse --check $(CURDIR)/wps/era5_to_int.patch 2>/dev/null || \
	    git -C $(SRC)/era5_to_int apply $(CURDIR)/wps/era5_to_int.patch
	rm -f $(WPSRUN)/ERA5:* $(WPSRUN)/met_em.*
	cd $(WPSRUN) && $(PY) $(SRC)/era5_to_int/era5_to_int.py -i -p $(ERA5) 2012-06-25_00 2012-06-26_00 3 \
	    > era5_to_int.out 2>&1
	cp $(WPS)/metgrid/METGRID.TBL.ARW $(WPSRUN)/metgrid/METGRID.TBL
	cd $(WPSRUN) && $(WPS)/_build/metgrid/metgrid > metgrid.out 2>&1
	grep -F "Successful completion of metgrid" $(WPSRUN)/metgrid.out
	rm -f $(WPSRUN)/ERA5:*
	touch $@

# A WRF run directory: the namelist with the forecast length ($(1), minutes) and history interval ($(2), s), the
# history field list, and the data files the namelist's physics read: Noah's and the surface layer's tables, RRTM's
# double-precision data (as WRF's own double-precision build links it) and the greenhouse-gas concentrations RRTM
# reads every run (WRF's default scenario, SSP2-4.5, which only matters for years after 2014).
define RUNDIR
	mkdir -p $(@D)
	sed -e 's/^ run_minutes .*/ run_minutes              = $(1),/' \
	    -e 's/^ history_interval_s .*/ history_interval_s       = $(2),/' namelist.input > $(@D)/namelist.input
	cp history.io $(@D)/
	for f in GENPARM.TBL LANDUSE.TBL SOILPARM.TBL VEGPARM.TBL; do ln -sf $(WRF)/run/$$f $(@D)/$$f; done
	ln -sf $(WRF)/run/RRTM_DATA_DBL $(@D)/RRTM_DATA
	ln -sf $(WRF)/run/CAMtr_volume_mixing_ratio.SSP245 $(@D)/CAMtr_volume_mixing_ratio
endef

$(WRFINPUT) $(WRFBDY) &: $(WPSRUN)/met.done namelist.input history.io $(BUILD)/wrf-build.done
	$(call RUNDIR,1440,3600)
	ln -sf $(WPSRUN)/met_em.d01.* $(REAL)/
	cd $(REAL) && $(WRF)/_build/main/real > real.log 2>&1
	grep -F "SUCCESS COMPLETE REAL_EM INIT" $(REAL)/real.log

# WRF's state after its physics initialization (albedo, emissivity, skin temperature, the soil and snow state), the
# first history frame of a one-step run, which the coupling's land surface and radiation read.
# (WRF names its history files with colons, which make cannot take as target names.)
$(INIT)/init.done: $(WRFINPUT) $(WRFBDY)
	$(call RUNDIR,3,180)
	sed -i 's/^ frames_per_outfile .*/ frames_per_outfile       = 1,/' $(INIT)/namelist.input
	ln -sf $(WRFINPUT) $(WRFBDY) $(INIT)/
	cd $(INIT) && $(WRF)/_build/main/wrf > wrf.log 2>&1
	grep -F "SUCCESS COMPLETE WRF" $(INIT)/wrf.log
	test -s "$(WRFOUT0)"
	touch $@

# ---------------------------------------------------------------- the EqWeFiC run
MODEL_FILES := $(shell find $(ROOT)/couplings/lib $(ROOT)/components/atmospheric_dynamics \
    $(ROOT)/components/atmospheric_radiation $(ROOT)/components/land_surface $(ROOT)/lib -name '*.esm')
$(CASE)/case.done: prepare_case.py $(WRFINPUT) $(WRFBDY) $(INIT)/init.done $(BUILD)/python.done $(ROOT)/tools/real_run_case.py \
    $(ROOT)/couplings/$(MODEL).esm $(ROOT)/couplings/$(MODEL).run.json $(MODEL_FILES)
	$(PY) prepare_case.py $(WRFINPUT) $(WRFBDY) "$(WRFOUT0)" $(CASE) --out $(OUT) --end $$(($(RUN_MINUTES) * 60))
	touch $@

$(PLAN)/plan.done: $(CASE)/case.done $(ESM) $(ESD_ROOT)/.pin-$(ESD_REV)
	rm -rf $(PLAN)
	cd $(CASE) && $(ESM) plan couplings/$(MODEL).run.json --out $(PLAN) > $(PLAN).log 2>&1
	touch $@

# The native tape runner (esm run). Another runner of the same plan gets its own output directory and marker.
$(OUT)/run.done: $(PLAN)/plan.done
	rm -rf $(OUT)
	mkdir -p $(OUT)
	$(ESM) run $(PLAN) > $(OUT)/run.log 2>&1
	touch $@

# The XLA runner of the same plan. --compiler xla changes how each operator's right-hand side is evaluated, not the
# plan, so plan-xla copies the native plan with its output sinks moved to OUT_XLA instead of planning again (1.5 h).
$(PLAN_XLA)/plan.done: $(PLAN)/plan.done retarget_plan.py
	$(PYTHON3) retarget_plan.py $(PLAN) $(PLAN_XLA) $(OUT_XLA)
	touch $@

$(OUT_XLA)/run.done: $(PLAN_XLA)/plan.done $(ESM_XLA)
	rm -rf $(OUT_XLA)
	mkdir -p $(OUT_XLA)
	$(ESM_XLA) run $(PLAN_XLA) --compiler xla > $(OUT_XLA)/run.log 2>&1
	touch $@

# ---------------------------------------------------------------- the WRF reference
$(REF)/wrf.done: $(WRFINPUT) $(WRFBDY)
	rm -f $(REF)/wrfout_d01_*
	$(call RUNDIR,$(RUN_MINUTES),$(HISTORY_S))
	ln -sf $(WRFINPUT) $(WRFBDY) $(REF)/
	cd $(REF) && $(WRF)/_build/main/wrf > wrf.log 2>&1
	grep -F "SUCCESS COMPLETE WRF" $(REF)/wrf.log
	touch $@

clean:
	rm -rf -- "$(BUILD)"
