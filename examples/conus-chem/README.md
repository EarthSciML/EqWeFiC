# CONUS with WRF-Chem's chemistry

Run WRF-Chem's `chem_opt = 170` chemistry (CBM-Z gas chemistry through KPP and the 8-section MOSAIC aerosol) over the contiguous United States, on the area, layers, physics and ERA5 meteorology of [`examples/conus36`](../conus36), and run EqWeFiC's column chemistry over that run's own columns. The example is a speed test: it measures what the chemistry costs per cell on a real grid, first at a resolution coarse enough to run today. `DX_KM` sets the grid spacing, so the same example can be run finer as EqWeFiC gets faster.

It is built in stages:

1. **The reference**: serial WRF-Chem on the grid, with its time per process.
2. **EqWeFiC's chemistry over WRF-Chem's columns**: a sample of the grid's columns, one at a time, driven by WRF-Chem's meteorology, photolysis rates and emissions. All columns in one run (`lift_case.py`, `run_grid.py`) work too; planning that run needs an EarthSciAST later than 0.23.0 (its `main` has what is needed, a way to lift a reaction system), and an EarthSciIntegrator built on it.
3. **The coupled run**, with the species carried by EqWeFiC's own dynamics. Not here yet.

## The case

| | |
| --- | --- |
| Domain | conus36's Lambert conformal area, 40 layers to 50 hPa, from 2012-06-25 00 UTC, 24 hours |
| Grid | `DX_KM=144` (default): 31 × 21 columns, time step 600 s. Also tried through the namelists only: 108 km (41 × 28, 450 s), 72 km (62 × 42, 360 s), 48 km (93 × 63, 225 s), 36 km (125 × 85, 180 s, conus36's own namelist) |
| Physics | conus36's: WSM6, New Tiedtke, Dudhia and RRTM, YSU, revised MM5, Noah, GWDO |
| Chemistry | CBM-Z and MOSAIC with 8 sections (`chem_opt = 170`), called every time step |
| Emissions | Human-made: made up (`make_emissions.py`: a suburban mixture spread by urban land, ammonia on cropland, a daily cycle in local solar time). Biogenic: Gunther (`bio_emiss_opt = 1`) |
| Other processes | Madronich photolysis every 30 min, Wesely dry deposition, vertical mixing, grid-scale rain scavenging (`wetscav_onoff = -1`; in EqWeFiC not yet for the aerosol), advection and horizontal diffusion of the species |
| Initial and boundary values | WRF-Chem's built-in profiles. WRF-Chem reads them at the inflow edges at the heights of the moment; EqWeFiC's coupled run uses the heights at the start, which changes the edge ozone by 9e-5 in the median and 2.8% at worst after 6 hours |

The settings are variables of the Makefile: `DX_KM`, `RUN_MINUTES` (1440), `TIME_STEP` and `CHEM_MINUTES` (0: from the grid spacing, and every time step), `HISTORY_S` (3600), `EMISSIONS` (`synthetic`), `PRECISION` of WRF-Chem (`single`, as WRF-Chem is normally built, or `double`).

**Left out in both models**, to be added later:

| Process | Why it is off |
| --- | --- |
| Convective transport of species | WRF-Chem stops with an error when `chem_conv_tr = 1` is used with the New Tiedtke scheme, which conus36 has |
| Cloud chemistry and in-cloud scavenging | They need another chemistry option and other microphysics in WRF-Chem |
| Aerosol effects on radiation and clouds | EqWeFiC has no component for them |
| Dust, sea salt and fires | EqWeFiC has no component for these emissions |

**What the case does not do right**, kept as WRF-Chem has it so that both models run the same case ([FORTRAN_BUGS.md](../../FORTRAN_BUGS.md)):

- **Biogenic emission by the wrong land use (B52).** The Gunther scheme reads tables for USGS land-use numbers with this grid's MODIS numbers. Evergreen forest and grassland emit nothing, cropland emits as conifer forest (isoprene 7.0e-3 ppm m/min in step 1, against 1.1e-4 from deciduous forest), and deciduous forest emits soil NO as farmland does (8.8e-3, against 9.1e-5 from cropland).
- **Isoprene and monoterpenes never reach the gas chemistry (B25).** WRF-Chem adds the biogenic emissions to the wrong species of this mechanism, so mainly the NO arrives.

**What EqWeFiC's column still lacks**: rain scavenging of the aerosol. WRF-Chem's `wetdep_ls` acts on sulfuric acid vapour and on every aerosol species; the column of this branch applies its component to the vapour only. In the one column of the sample with rain that matters, WRF-Chem removes up to 0.9 % of a species in a 600 s step. A separate change adds it (#115), and the figures below are from before it. The vapour's removal comes before the aerosol in EqWeFiC and after it in WRF-Chem, with or without that change: in the first step of the run's column with the largest vapour difference, a raining one, that is 2.8 % of the vapour, and 0.06 % with WRF-Chem's order.

`namelist.chem` sets `mozart_ph_diag = 1` although this mechanism is not MOZART: without it MOSAIC writes outside arrays that WRF did not allocate, and this case stops after its first step (B51). With cloud chemistry off the switch only allocates the arrays and stores an aerosol pH.

The sample's columns come from a second WRF-Chem run cut into tiles of 3 × 3 columns, because the recorder records the first column of a tile. **That run does not give the untiled run's fields** (N144): after 24 hours the root-mean-square difference is 0.09 m/s in U, 0.056 K in potential temperature, 0.15 % in O3 and 3.6 % in NO2. The columns are real columns of the tiled run, and are compared with that run only.

## Build and run

The packages are those of conus36, and WRF-Chem's KPP also needs the Flex library `libfl.a` (`libfl-dev` on Ubuntu 24.04). The first build downloads conus36's input data (31 GB, from servers that need no account; [conus36's README](../conus36) names them), and its geography unpacks to 29 GB.

```sh
cd EqWeFiC/examples/conus-chem
make reference                 # WPS, real.exe and wrf.exe with chemistry
make met-reference             # the same grid without chemistry
make sample HISTORY_S=600      # WRF-Chem again, recording the forcing and state of a sample of columns
make columns HISTORY_S=600     # WRF-Chem again, recording those of every column at every step
```

EqWeFiC's columns, from the case that `validation/wrfchem-column/build_case.sh` writes for the 59-layer column, with `plan_one` and `run_plan` of EarthSciIntegrator (the figures below are from `cbb400a6`; [`examples/chem-column`](../chem-column) says how to build `run_plan`, and `plan_one` is an example of its crate `earthsci-integrator-planner`) and `ESD_ROOT` set as there (`$RUN` and `$SAMPLE` are the `reference` run's directory in the build directory and its `-sample` twin, `$WRF` the WRF-Chem source):

```sh
python3 column_case.py <case> mx_w_r15.run.json rule-600 --levels 40 --chem-s 600
(cd rule-600/couplings && plan_one mx_w_r15.run.json ../../plan-600)
python3 column_requests.py $SAMPLE/sample.json $SAMPLE rule-600 $WRF requests.jsonl --mode wrf-chem
python3 run_sample.py rule-600 plan-600 requests.jsonl out --profile -- run_plan
python3 sample_table.py $SAMPLE/sample.json out --wrf $RUN
python3 compare_columns.py requests.jsonl out
python3 split_profile.py out
python3 gas_solver.py $SAMPLE/sample.json $SAMPLE $WRF gas --profiles out
```

`BUILD=<dir>` puts the build directory somewhere other than `.build`. If you have run conus36, `CONUS36_BUILD=<its build directory>` uses its WPS and input data and downloads nothing. Copying or linking only its `data` directory into a new build is not enough: make compares the files' dates with the checkout's checksum lists and may download the data again.

**What the build needs**, measured from an empty directory in one go, with the ERA5 files already there (about 30 minutes more to download them), `JOBS=8`, on a Xeon Gold 6248:

| Step | Time | Memory |
| --- | ---: | ---: |
| WPS, conus36's `real.exe` and the geography (`make conus36`) | 13 min | 2.3 GB |
| WRF-Chem, two passes (`make build`) | 1 h 36 min | 6.0 GB |
| `make reference HISTORY_S=600`, one thread, with its inputs | 44 min | 0.5 GB |

Disk: 41 GB, and 28 GB for the ERA5 files. Of the 41 GB, 32 GB are the geography and its archive, and 6 GB the reference's history. A second build in another directory gave the same reference, bit for bit. WRF-Chem compiles for so long because one generated file, `kpp_mechanism_driver`, takes about half an hour by itself.

| File | |
| --- | --- |
| `namelists.py` | The namelists of a grid spacing, from conus36's |
| `make_emissions.py` | The made-up emissions (`wrfchemi_*`) |
| `wrf-timers.patch` | Timers around each process of WRF-Chem, one line of JSON per step (`timers.jsonl`) |
| `process_times.py` | The table of time per process from those lines |
| `sample_columns.py` | Chooses the sample: columns by land or sea, day or night, cloud, and clean or polluted air |
| `column_case.py` | EqWeFiC's column case with this grid's layers and time step |
| `wrf-columns.patch` | Writes every column's forcing, start state and end state at every step (`ESM_COLUMNS=<dir>`) |
| `column_forcing.py` | Those records as NetCDF files under the case's variable names |
| `column_requests.py` | The columns' forcing and start state as `run_plan --serve` requests |
| `run_sample.py` | Runs the sample and measures each column |
| `sample_table.py` | The cost by kind of column, and by process beside WRF-Chem's |
| `compare_columns.py` | The end states against WRF-Chem's |
| `lift_case.py` | The column case as one run over all columns of the grid |
| `run_grid.py` | That run from `column_forcing.py`'s files, and its end states against WRF-Chem's |
| `split_profile.py` | The time by document: calls, what a call serves, ms; several runners' side by side |
| `render_equations.py` | The equations of a coupled document as they are written, one component at a time, with the schemes that define its derivatives |
| `gas_solver.py`, `gas_solver.f90` | WRF-Chem's compiled gas solver by itself on the sample's levels: steps, time and results, without running WRF |
| `wrf-double.patch` | What WRF-Chem needs to compile with `PRECISION=double` |
| `wrf-no-aerosol-shortwave.patch` | Removes the aerosol's scattering from the Dudhia shortwave (`AEROSOL_SHORTWAVE=off`) |

WRF-Chem is WRF v4.8.0 with EqWeFiC's recording hooks (the pin of `examples/chem-column`), conus36's `wrf-consistency.patch`, the timers, and the record of the columns.

`AEROSOL_SHORTWAVE=off` builds and runs WRF-Chem without the aerosol's effect on the shortwave, with `wrf-no-aerosol-shortwave.patch`, in directories of its own beside the unpatched ones. The patch sets the dry PM2.5 and the aerosol water that the Dudhia scheme scatters by to zero. This case leaves out the aerosol's effect on radiation (`aer_ra_feedback = 0`), but the scheme applies it whenever WRF-Chem passes those two fields, and no namelist setting turns that off. It was the only way the chemistry changed the weather here: in double precision at 144 km, the patched run's winds, temperature, moisture, cloud and rain equal those of WRF without chemistry bit for bit at every step compared over 6 hours. The unpatched run differs from it after 6 hours by 1.1% in the west-east wind and 0.4% in water vapour (root mean square, relative to the field). Runs in which the chemistry does not act on the weather are compared with the patched one. Leave `wrf-columns.patch` out of a double-precision build (`WRF_PATCHES`): a build with it stopped in the first step.

## Cost

### WRF-Chem

Single precision, one thread of an Intel Xeon Gold 6248 (2.50 GHz), 144 km grid (651 columns of 40 layers), 600 s steps, mean over steps 2 to 144 of the 24 hours:

| Process | ms per column and step | µs per cell and step | share |
| --- | ---: | ---: | ---: |
| Whole step | 26.2 | 656 | 100 % |
| Gas-particle transfer, with movement between sections | 21.1 | 528 | 80.5 % |
| Gas chemistry | 2.39 | 59.8 | 9.1 % |
| Aerosol optics (every 30 min, for photolysis) | 0.94 | 23.6 | 3.6 % |
| Coagulation and nucleation | 0.36 | 8.9 | 1.4 % |
| Photolysis (every 30 min) | 0.23 | 5.9 | 0.9 % |
| Vertical mixing and dry deposition | 0.22 | 5.4 | 0.8 % |
| Rain scavenging, emissions, diagnostics | 0.03 | 0.9 | 0.1 % |
| Advection of the species | 0.41 | 10.2 | 1.5 % |
| Horizontal diffusion of the species | 0.08 | 2.1 | 0.3 % |
| Dynamics, physics and transport of water | 0.33 | 8.2 | 1.2 % |

**Double precision costs WRF-Chem 2 % more**: 27.6 against 27.1 ms per column and step, over the first six hours, in one job on one core. The chemistry takes 26.4 against 26.3 ms, and the species' transport 0.84 against 0.50 ms. So the comparison with EqWeFiC below, which is in double precision, does not depend on WRF-Chem's precision. `PRECISION=double` builds WRF-Chem this way.

The same grid without chemistry takes 0.22 ms per column and step on the same processor model. The 24 hours take 42 minutes with chemistry, and use 0.5 GB of memory. The cost hardly changes over the day: the gas-particle transfer's 4-hour means lie between 20.6 and 21.9 ms.

### EqWeFiC beside WRF-Chem

The sample is 47 columns at six times of the 24 hours, two or three for each combination of land or sea, day or night, cloud or clear, and clean or polluted. All 47 run in the mode that follows WRF-Chem's own rules, in double precision, on one thread of the same processor model. The mean weights each column by its class's share of the grid's columns. WRF-Chem's figures are those above.

| ms per column and 600 s step | EqWeFiC | WRF-Chem | ratio |
| --- | ---: | ---: | ---: |
| Gas-particle transfer, with movement between sections | 1399 | 21.1 | 66 |
| Gas chemistry | 197 | 2.39 | 82 |
| Vertical mixing, dry deposition, rain scavenging | 6.2 | 0.23 | 27 |
| Nucleation and coagulation | 2.6 | 0.36 | 7 |
| Emissions | 2.5 | 0.002 | |
| Together | 1609 | 24.1 | 67 |

WRF-Chem's photolysis and aerosol optics have no counterpart here, because the columns are given WRF-Chem's photolysis rates.

**The cost varies little between columns**: 7.5 to 12.4 billion instructions, 9.9 in the mean.

| Kind | Columns | 10⁹ instructions | Equilibrium's section iterations | Gas steps per level |
| --- | ---: | ---: | ---: | ---: |
| Land / sea | 24 / 23 | 10.0 / 9.6 | 14400 / 14500 | 14.1 / 11.7 |
| Day / night | 24 / 23 | 10.0 / 9.8 | 13700 / 15800 | 16.5 / 8.3 |
| Clear / cloud | 23 / 24 | 10.0 / 9.9 | 14400 / 14400 | 13.1 / 15.4 |
| Clean / polluted | 23 / 24 | 9.4 / 10.5 | 13300 / 15600 | 12.6 / 14.8 |

Within a column the equilibrium's work is in the cold, dry upper half: by WRF-Chem's iterations in its first two equilibrium calls, the four groups of ten layers from the ground up hold 4, 13, 41 and 42 %.

A 60 s step from the same states costs 0.65 s (4.2 billion instructions): 482 ms for the gas-particle transfer and 150 ms for the gas chemistry.

The sample has no columns at the grid's edge, no other season, and one column only with rain that matters.

### Both do the same work

| Mean per level and 600 s step | EqWeFiC | WRF-Chem |
| --- | ---: | ---: |
| Gas chemistry: steps accepted | 12.9 | 12.8 |
| Gas chemistry: steps rejected | 3.1 | 3.0 |
| Gas chemistry: Jacobians | 15.9 | 12.8 |
| Gas chemistry: factorizations | 15.9 | 15.8 |
| Gas chemistry: right-hand sides | 31.8 | 28.6 |
| Gas-particle sub-steps | 6.0 | 6, inferred |
| Equilibrium: iterations per section (WRF-Chem: activity evaluations) | 46.5 | 45.2 |

WRF-Chem's gas counts are KPP's own, from its compiled solver called on the recorded inputs (`gas_solver.py`); it returns the recorded results exactly, in 59 µs per level. The recorder does not keep WRF-Chem's number of gas-particle sub-steps: 6 is inferred from the most common number of activity evaluations, 8 per section, which fits two entry solves and six sub-steps.

So the difference is the cost of each piece. An attempted step of the gas chemistry takes 0.31 ms per level, against 3.8 µs. EqWeFiC's 197 ms of gas chemistry are:

| | ms |
| --- | ---: |
| Jacobian document | 83 |
| Right-hand-side document | 26 |
| Factorizations (dense, 66 × 66; KPP's are sparse, 626 nonzeros) | about 40 |
| Solves | about 8 |
| Assembling the matrix | about 9 |
| Step control and the rest | about 31 |

The linear algebra's figures are estimates from sampling the processor time by function.

EqWeFiC's 1399 ms of gas-particle transfer and movement between sections are below. There is no Jacobian and no linear solve in them: this mode relaxes the equilibrium as WRF-Chem does and steps the transfer explicitly. A call serves the sections still iterating, or one level's eight sections; "all" is the whole column.

| | ms | Calls per column and step | Served by a call |
| --- | ---: | ---: | --- |
| Equilibrium: residual document | 861 | 4548 | 3.6 sections |
| Equilibrium: the relaxation's steps, outside documents | 58 | | |
| Tiny amounts absorbed before each sub-step | 93 | 240 | 1 level |
| Activities and surface equilibria, computed once for the sub-step | 79 | 240 | 1 level |
| Water after the equilibrium, and as stored | 61 | 240 + 240 | 1 level |
| Transfer: right-hand side and its held inputs | 59 | 240 + 240 | 1 level |
| Salts formed again after the transfer | 38 | 240 | 1 level |
| Salts and sulfate ratio for the phase update, computed once | 28 | 240 | 1 level |
| Length of the sub-step | 30 | 240 | 1 level |
| Phase decisions, and restart of the equilibrium | 23 | 3 × 240 | 1 level |
| Quantities for forming the salts, computed once | 18 | 240 | 1 level |
| Water uptake with the Kelvin effect | 16 | 20 + 2 | all |
| Movement between sections | 5 | 1 + 1 | all |
| Nonvolatile gases, transfer coefficients and other single calls | 11 | 7 | all |
| Step control, copies and the rest | 18 | | |

The residual is evaluated 1.10 times per section iteration: once in every pass, and once more for the sections still iterating after a pass that dissolves a small salt. The two solves at the entry take 98 ms each, with 30 sections in a mean call; the solves in the sub-steps take 723 ms, with 2.6.

WRF-Chem's 21.1 ms, split by sampling its call stacks over the first two hours of the run:

| | WRF-Chem, ms | EqWeFiC, ms | ratio |
| --- | ---: | ---: | ---: |
| Equilibrium | 16.0 | 919 | 57 |
| Everything else | 5.1 | 480 | 94 |
| of it: movement between sections | 0.1 | 5 | |

The rest of WRF-Chem's is the transfer coefficients and wet diameters (1.7 ms), the sub-steps' updates (1.0), checks and dry properties (0.7), surface equilibria and fluxes (0.6), the phase state with the Kelvin effect (0.4) and the mapping of the species and what the samples do not assign (0.6).

### Agreement

Difference of the end state from WRF-Chem's after one 600 s step, root mean square over the column's layers and relative to the value's own, in the worst of the 47 columns: O3 1e-6, NO2 1.4e-3, HNO3 8e-5, NH3 7e-3, sulfate over all sections 6e-4 (the raining column), nitrate 1.5e-2.

**The particle number** differs by up to 7e-4 in the same measure, and in 6 of the 47 columns it is negative in a section. Coagulation read one recorded column's dry mass, volume and density, and the number was not fitted to its section. #116 corrects both; no column is negative with it, and the median difference of the number falls from 3e-4 to 4e-6. The figures above are from before it.

The tolerance mode (converged solves instead of WRF-Chem's rules) does not run on these columns yet: its first equilibrium solve fails.

### All columns in one run

The 651 columns together, on a Xeon Gold 6248 with one thread, 8 columns taken at a time (`run_grid.py`), with the corrections of #115 and #116. Each of the four steps starts from WRF-Chem's state, so they show how the cost and the differences vary over the day, not how differences build up in a long run. The node was busy with other work, so the times are rough.

| Step | Hours into the run | ms per column and step | GB while it runs | GB at most |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 0.5 | 2,001 | 1.65 | 4.13 |
| 6 | 1 | 1,944 | 1.66 | 4.34 |
| 33 | 5.5 | 1,644 | 1.69 | 4.17 |
| 87 | 14.5 | 1,748 | 1.69 | 3.96 |

One step of the whole grid takes 18 to 22 minutes. The most memory is reached when `run_plan` writes the end states of all columns as one JSON file.

Difference from WRF-Chem's end state, in the measure above, over all columns and the four steps:

| | median | 99th percentile | largest |
| --- | ---: | ---: | ---: |
| O3 | 6e-7 | 4e-6 | 1e-5 |
| NO2 | 9e-5 | 9e-4 | 1.2e-3 |
| HNO3 | 2e-6 | 1.4e-4 | 2.5e-4 |
| NH3 | 4e-5 | 2.1e-2 | 0.27 |
| H2SO4 vapour | 7e-5 | 7e-3 | 2.7e-2 (the order of its scavenging) |
| Sulfate, by section | 9e-6 | 1.8e-3 | 3.2e-3 |
| Nitrate, by section | 5e-5 | 1.9e-2 | 3.4e-2 |
| Ammonium, by section | 4e-6 | 1.4e-3 | 1.5e-2 |
| Organic carbon, by section | 1e-7 | 4e-4 | 6e-4 |
| Particle number, by section | 8e-5 | 2.5e-3 | 3.4e-3 |

No column has a negative particle number. The largest NH3 difference, in one column of step 3, has not been looked into. For step 3, in a run without the corrections of #116, 12 columns were also run one at a time: all 205,440 values of their end states are the same as in the run of the whole grid.
