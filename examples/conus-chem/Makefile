# CONUS with WRF-Chem's chem_opt = 170 (CBM-Z gas chemistry, 8-section MOSAIC aerosol) from ERA5 (2012-06-25 00 UTC),
# on the area, layers and physics of examples/conus36 at a grid spacing that is one setting. Stage 1: the serial
# WRF-Chem reference, with its time per process.
.DEFAULT_GOAL := reference
.DELETE_ON_ERROR:
SHELL := /bin/sh
ROOT := $(abspath ../..)
BUILD ?= $(CURDIR)/.build
SRC := $(BUILD)/src
JOBS ?= 2

# The settings of the case. TIME_STEP and CHEM_MINUTES of 0 mean: the time step from the spacing (namelists.py), and
# chemistry at every time step. HISTORY_S is the interval of the history files. EMISSIONS names the human-made
# emissions; synthetic (make_emissions.py) is the only one so far. PRECISION of WRF-Chem: single, as WRF-Chem is
# normally built, or double. AEROSOL_SHORTWAVE: on is WRF-Chem as it is, whose Dudhia shortwave scatters by PM2.5 even
# with aer_ra_feedback = 0; off removes that (wrf-no-aerosol-shortwave.patch), in a build and runs of its own.
DX_KM ?= 144
RUN_MINUTES ?= 1440
TIME_STEP ?= 0
CHEM_MINUTES ?= 0
HISTORY_S ?= 3600
EMISSIONS ?= synthetic
PRECISION ?= single
AEROSOL_SHORTWAVE ?= on
ifeq ($(filter $(EMISSIONS),synthetic),)
$(error EMISSIONS must be synthetic, not $(EMISSIONS))
endif
ifeq ($(filter $(PRECISION),single double),)
$(error PRECISION must be single or double, not $(PRECISION))
endif
ifeq ($(filter $(AEROSOL_SHORTWAVE),on off),)
$(error AEROSOL_SHORTWAVE must be on or off, not $(AEROSOL_SHORTWAVE))
endif

GRID := $(DX_KM)km$(if $(filter-out 0,$(TIME_STEP)),-$(TIME_STEP)s)
P := $(filter double,$(PRECISION))
KIND := $(if $(P),-double)$(if $(filter off,$(AEROSOL_SHORTWAVE)),-no-aerosol-shortwave)
TAG := $(GRID)$(KIND)
# WPS, the input data, and the Python environment are examples/conus36's, built there (its WRF is what WPS links to).
CONUS36_BUILD ?= $(BUILD)/conus36
WPS := $(CONUS36_BUILD)/src/WPS
PY := $(CONUS36_BUILD)/venv/bin/python
WPSRUN := $(BUILD)/wps-$(DX_KM)km
WRF := $(SRC)/WRF$(KIND)
WRF_DONE := $(BUILD)/wrf-build$(KIND).done
INPUT_MET := $(BUILD)/real-met-$(TAG)
INPUT := $(BUILD)/real-$(TAG)
MET := $(BUILD)/wrf-met-$(TAG)-$(RUN_MINUTES)min
REF := $(BUILD)/wrf-$(TAG)-$(if $(filter-out 0,$(CHEM_MINUTES)),chem$(CHEM_MINUTES)min-)$(EMISSIONS)-$(RUN_MINUTES)min
SAMPLE := $(REF)-sample
COLUMNS := $(REF)-columns
NAMELISTS := $(PY) namelists.py --dx-km $(DX_KM) --time-step $(TIME_STEP)

export OMP_NUM_THREADS := 1

# EqWeFiC's instrumented WRF-Chem (WRF v4.8.0), the commit examples/chem-column uses, and three patches: conus36's
# two consistency changes of the dynamics, a timer around each process, and a record of every column's forcing and state.
WRF_URL := https://github.com/ctessum-claude/WRF.git
WRF_REV := aceda1d770e2b437b6f5bad9290a2fec96ccc8dd
WRF_PATCHES ?= ../conus36/wrf-consistency.patch wrf-timers.patch wrf-columns.patch $(if $(P),wrf-double.patch) $(if $(filter off,$(AEROSOL_SHORTWAVE)),wrf-no-aerosol-shortwave.patch)
FETCH := $(ROOT)/examples/thunderstorm/fetch.sh

.PHONY: reference met-reference sample columns inputs build conus36 clean show
reference: $(REF)/wrf.done
met-reference: $(MET)/wrf.done
sample: $(SAMPLE)/wrf.done
columns: $(COLUMNS)/wrf.done
inputs: $(INPUT)/real.done
build: $(WRF_DONE)
conus36: $(CONUS36_BUILD)/inputs.done
show:
	@python3 namelists.py --dx-km $(DX_KM) --time-step $(TIME_STEP) show

ERA5_TO_INT_REV := $(shell sed -n 's/^ERA5_TO_INT_REV := //p' ../conus36/Makefile)
# ---------------------------------------------------------------- WPS, geography, ERA5 and Python from conus36
$(CONUS36_BUILD)/inputs.done:
	$(MAKE) -C ../conus36 BUILD=$(CONUS36_BUILD) JOBS=$(JOBS) $(CONUS36_BUILD)/wps-build.done \
	    $(CONUS36_BUILD)/data/WPS_GEOG/.done $(CONUS36_BUILD)/data/era5/.done $(CONUS36_BUILD)/python.done \
	    $(CONUS36_BUILD)/src/era5_to_int/.pin-$(ERA5_TO_INT_REV)
	git -C $(CONUS36_BUILD)/src/era5_to_int apply --reverse --check $(ROOT)/examples/conus36/wps/era5_to_int.patch \
	    2>/dev/null || git -C $(CONUS36_BUILD)/src/era5_to_int apply $(ROOT)/examples/conus36/wps/era5_to_int.patch
	touch $@

# ---------------------------------------------------------------- WRF-Chem
$(WRF)/.pin-$(WRF_REV):
	$(FETCH) $(WRF_URL) $(WRF_REV) $(WRF) --submodules

# WRF's legacy build wants one netCDF prefix holding both the C and the Fortran library.
$(BUILD)/netcdf/.done:
	mkdir -p $(BUILD)/netcdf/include $(BUILD)/netcdf/lib $(BUILD)/netcdf/bin
	for f in netcdf.inc netcdf.mod typesizes.mod; do ln -sf "$$(nf-config --includedir)/$$f" $(BUILD)/netcdf/include/; done
	ln -sf "$$(nc-config --includedir)/netcdf.h" $(BUILD)/netcdf/include/
	ln -sf "$$(gcc -print-file-name=libnetcdf.so)" "$$(gfortran -print-file-name=libnetcdff.so)" $(BUILD)/netcdf/lib/
	ln -sf "$$(command -v nc-config)" "$$(command -v nf-config)" $(BUILD)/netcdf/bin/
	touch $@

# Serial GNU build (configure option 32, no nesting) of em_real with chemistry and KPP. On a clean tree the KPP
# coupler's registry pass runs before the main one has written Registry/io_boilerplate_temporary.inc, so KPP's code
# is not generated; the second pass has it.
# In double precision, -fdefault-real-8 alone turns DOUBLE PRECISION into 16 bytes, which MOSAIC, KPP's drivers and the
# photolysis do not compile with; -fdefault-double-8 keeps it at 8. wrf-double.patch changes the few explicit 4-byte reals that then do not match.
WRF_ENV := NETCDF=$(BUILD)/netcdf WRF_EM_CORE=1 WRF_NMM_CORE=0 WRF_DA_CORE=0 WRF_PLUS_CORE=0 WRF_CHEM=1 WRF_KPP=1 \
    YACC='yacc -d' FLEX_LIB_DIR="$$(dirname "$$(gcc -print-file-name=libfl.a)")"
$(WRF_DONE): $(WRF)/.pin-$(WRF_REV) $(BUILD)/netcdf/.done $(WRF_PATCHES)
	for p in $(WRF_PATCHES); do p=$$(realpath $$p); \
	    git -C $(WRF) apply --reverse --check $$p 2>/dev/null || git -C $(WRF) apply $$p || exit 1; \
	done
	cd -P $(WRF) && printf '32\n0\n' | env $(WRF_ENV) ./configure $(if $(P),-r8) > configure.log 2>&1
	$(if $(P),sed -i '/^PROMOTION/s/-fdefault-real-8/& -fdefault-double-8/' $(WRF)/configure.wrf)
	cd -P $(WRF) && env $(WRF_ENV) ./compile -j $(JOBS) em_real > compile.log 2>&1
	cd -P $(WRF) && test -x main/wrf.exe || env $(WRF_ENV) ./compile -j $(JOBS) em_real > compile2.log 2>&1
	test -x $(WRF)/main/wrf.exe && test -x $(WRF)/main/real.exe
	touch $@

# ---------------------------------------------------------------- the grid: geogrid, orography statistics, metgrid
# As examples/conus36 does it (its Makefile says why), on this grid.
$(WPSRUN)/met.done: namelists.py ../conus36/wps/namelist.wps | $(CONUS36_BUILD)/inputs.done
	rm -rf $(WPSRUN)
	mkdir -p $(WPSRUN)/geogrid $(WPSRUN)/metgrid $(WPSRUN)/stub
	ln -s $(CONUS36_BUILD)/data/WPS_GEOG $(WPSRUN)/WPS_GEOG
	$(NAMELISTS) wps $(WPSRUN)/namelist.wps
	cp $(WPS)/geogrid/GEOGRID.TBL.ARW $(WPSRUN)/geogrid/GEOGRID.TBL
	cp $(WPS)/metgrid/METGRID.TBL.ARW $(WPSRUN)/metgrid/METGRID.TBL
	cd $(WPSRUN) && $(WPS)/_build/geogrid/geogrid > geogrid.out 2>&1
	grep -F "Successful completion of geogrid" $(WPSRUN)/geogrid.out
	touch $(WPSRUN)/stub/cartopy.py
	cd $(WPSRUN) && PYTHONPATH=$(WPS)/util:$(WPSRUN)/stub $(PY) $(WPS)/util/compute_gwdo.py -hp > compute_gwdo.out 2>&1
	cd $(WPSRUN) && $(PY) $(CONUS36_BUILD)/src/era5_to_int/era5_to_int.py -i -p $(CONUS36_BUILD)/data/era5 \
	    2012-06-25_00 2012-06-26_00 3 > era5_to_int.out 2>&1
	cd $(WPSRUN) && $(WPS)/_build/metgrid/metgrid > metgrid.out 2>&1
	grep -F "Successful completion of metgrid" $(WPSRUN)/metgrid.out
	rm -f $(WPSRUN)/ERA5:*
	touch $@

# ---------------------------------------------------------------- real.exe and wrf.exe, without and with chemistry
# RUNDIR makes a run directory: the namelist (options $(1)), conus36's history fields and the tables the physics read.
define RUNDIR
	rm -rf $(@D) && mkdir -p $(@D)
	$(NAMELISTS) $(1) wrf $(@D)/namelist.input
	cp ../conus36/history.io $(@D)/
	for f in GENPARM.TBL LANDUSE.TBL SOILPARM.TBL VEGPARM.TBL; do ln -s $(WRF)/run/$$f $(@D)/$$f; done
	ln -s $(WRF)/run/RRTM_DATA$(if $(P),_DBL) $(@D)/RRTM_DATA
	ln -s $(WRF)/run/CAMtr_volume_mixing_ratio.SSP245 $(@D)/CAMtr_volume_mixing_ratio
endef
define REAL
	$(RUNDIR)
	ln -s $(WPSRUN)/met_em.d01.* $(@D)/
	cd $(@D) && $(WRF)/main/real.exe > real.log 2>&1
	grep -F "SUCCESS COMPLETE REAL_EM INIT" $(@D)/real.log
endef
CHEM := --chem namelist.chem --chem-minutes $(CHEM_MINUTES)
RUN := --minutes $(RUN_MINUTES) --history-s $(HISTORY_S)

$(INPUT_MET)/real.done: $(WPSRUN)/met.done $(WRF_DONE)
	$(call REAL,)
	touch $@
$(INPUT)/real.done: $(WPSRUN)/met.done $(WRF_DONE) namelist.chem make_emissions.py
	$(call REAL,$(CHEM))
	$(PY) make_emissions.py $(WPSRUN)/geo_em.d01.nc $(@D)/wrfinput_d01 $(@D)
	touch $@

$(MET)/wrf.done: $(INPUT_MET)/real.done
	$(call RUNDIR,$(RUN))
	ln -s $(INPUT_MET)/wrfinput_d01 $(INPUT_MET)/wrfbdy_d01 $(@D)/
	cd $(@D) && ESM_TIMERS=timers.jsonl $(WRF)/main/wrf.exe > wrf.log 2>&1 || true
	grep -F "SUCCESS COMPLETE WRF" $(@D)/wrf.log
	touch $@
$(REF)/wrf.done: $(INPUT)/real.done
	$(call RUNDIR,$(CHEM) $(RUN))
	ln -s $(INPUT)/wrfinput_d01 $(INPUT)/wrfbdy_d01 $(INPUT)/wrfchemi_* $(@D)/
	cd $(@D) && ESM_TIMERS=timers.jsonl $(WRF)/main/wrf.exe > wrf.log 2>&1 || true
	grep -F "SUCCESS COMPLETE WRF" $(@D)/wrf.log
	touch $@

# The reference once more in tiles of 3 x 3 columns, with the dump hooks on for the columns sample_columns.py chooses
# (WRF stops with smaller tiles). A first run of one step lists the tiles. It needs a reference with a history frame at
# every step (HISTORY_S = the time step).
DUMPS := emissions,cbmz_kpp,mosaic,wetdep_ls,wesely,chem_vertmx,mosaic_drydep
SAMPLE_STEPS ?= 6,33,60,87,114,141
$(SAMPLE)/wrf.done: $(REF)/wrf.done sample_columns.py
	$(call RUNDIR,$(CHEM) $(RUN) --tile 3)
	ln -s $(INPUT)/wrfinput_d01 $(INPUT)/wrfbdy_d01 $(INPUT)/wrfchemi_* $(@D)/
	mkdir $(@D)/dumps $(@D)/tiles
	cp -P $(@D)/*.TBL $(@D)/RRTM_DATA $(@D)/CAMtr* $(@D)/wrf*_d01 $(@D)/history.io $(@D)/tiles/
	$(NAMELISTS) $(CHEM) --minutes 10 --history-s $(HISTORY_S) --tile 3 wrf $(@D)/tiles/namelist.input
	cd $(@D)/tiles && $(WRF)/main/wrf.exe > wrf.log 2>&1 || true
	$(PY) sample_columns.py $(REF) $(@D)/tiles/wrf.log $(@D)/sample.json --steps $(SAMPLE_STEPS) > $(@D)/sample.txt
	cd $(@D) && ESM_DUMP=$(DUMPS) ESM_DUMP_DIR=dumps ESM_DUMP_CALLS=$$(sed -n 's/.*ESM_DUMP_CALLS=//p' sample.txt) \
	    $(WRF)/main/wrf.exe > wrf.log 2>&1 || true
	grep -F "SUCCESS COMPLETE WRF" $(@D)/wrf.log
	touch $@

# The reference once more, writing the forcing, start state and end state of every column at every step to columns/
# (column_forcing.py reads them). HISTORY_S must be the time step, since the meteorology comes from the history file.
$(COLUMNS)/wrf.done: $(INPUT)/real.done
	$(call RUNDIR,$(CHEM) $(RUN))
	ln -s $(INPUT)/wrfinput_d01 $(INPUT)/wrfbdy_d01 $(INPUT)/wrfchemi_* $(@D)/
	mkdir $(@D)/columns
	cd $(@D) && ESM_COLUMNS=columns $(WRF)/main/wrf.exe > wrf.log 2>&1 || true
	grep -F "SUCCESS COMPLETE WRF" $(@D)/wrf.log
	touch $@

clean:
	rm -rf -- "$(BUILD)"
