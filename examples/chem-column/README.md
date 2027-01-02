# Single-column WRF-Chem chemistry: CBM-Z and MOSAIC

Run WRF-Chem's `chem_opt = 170` chemistry (CBM-Z gas chemistry through KPP and the 8-section MOSAIC aerosol) on WRF's idealized `em_scm_xy` column, then run EqWeFiC's EqAtmChem column with MOSAIC's aerosol as state (`couplings/eqatmchem_scm_aerosol.esm`) over the same 430 chemistry steps of 60 s and compare the two. The column is the Weisman–Klemp sounding over Kansas (37.6 N, 96.7 W) with 59 levels to 20 km. The run starts at 1997-06-20 12 UTC (about 05:30 local solar time, under an hour after sunrise) and ends at 19:10 UTC (about 12:40 solar time). Anthropogenic emissions are synthetic and hourly; biogenic emissions are Gunther's.

WRF-Chem runs the whole model: dynamics, physics and chemistry. EqWeFiC runs the chemistry: emissions, vertical mixing and dry deposition, gas chemistry, and MOSAIC's aerosol processes, in WRF-Chem's order. Each step takes WRF-Chem's meteorology, photolysis rates, emission rates and deposition inputs for that step. There are two kinds of run:

- **Free runs.** Our chemistry state is carried from step to step. The first step starts from WRF-Chem's initial state. Each later step starts from our end state plus WRF-Chem's change between its steps (what its dynamics did to the chemistry), so our errors accumulate over the 430 steps. WRF-Chem's change between steps includes its floor of 1e-16 on every species at the start of its chemistry, so where our value is below WRF-Chem's and WRF-Chem's value drops, our start value can be slightly negative (at most −1.3e-15 ppmv of a gas and −5.4e-14 mol/mol of a particle species here). These values are passed on as they are, since clipping them would add mass; they are far below anything the comparison reports, and WRF-Chem's own states have none.
- **Reset runs.** Every step starts from WRF-Chem's state at that step, so each step's error is its own.

Each kind runs in two modes (see `validation/wrfchem-column/README.md`):

- **WRF-Chem rule** (validation): every MOSAIC procedure as WRF-Chem does it, so a step should reproduce WRF-Chem's.
- **Tolerance** (science): the same equations integrated to convergence (ASTEM sub-steps by step-doubling error control at relative tolerance 1e-5, and the gas chemistry with step sizes chosen on each level from that level's own error, so that a cell's result does not depend on what the rest of the domain holds). MESA, the solid-salt equilibrium, is a complementarity problem with MOSAIC's shared-ion limits (a salt can only form while the liquid ions it shares stay non-negative), solved by pseudo-time continuation before the sub-steps and by semismooth Newton after each of them (with EarthSciIntegrator's `newton.shift`, which keeps the step finite where the salts' Newton matrix is singular). Emissions and vertical mixing advance together in one leaf under the same error control. The particle deposition velocity is held over each step of that leaf; the WRF-Chem-rule mode holds it over the whole chemistry step. WRF-Chem's own MOSAIC step is not converged, so this mode is not expected to match WRF-Chem.

**What a particle remembers from the last step.** Between its points of crystallization and deliquescence a particle is liquid if it was liquid before. MOSAIC keeps this memory as the *hysteresis water* of each aerosol section, and so does the model, as the state `Aerosol.hysw` in both modes. At the end of the gas-particle exchange it is set to the water the section would hold at a water activity of 0.6 if the section is all liquid, and to zero otherwise. Section moving, coagulation, vertical mixing, dry deposition and rain then carry it with the particles to the next step, where a section that still holds more than half of its water at 0.6 stays liquid below its deliquescence point.

- **WRF-Chem rule:** whether a section is all liquid is decided before the sub-steps of the exchange, as WRF-Chem decides it. A section that dries or dissolves during the sub-steps changes its memory one step later.
- **Tolerance:** it is decided from the state at the end of the exchange, because this mode holds no phase over a step. Over the 430 reset steps the two choices differ in 32 of 202,960 sections, each of which WRF-Chem changes one step later.

A run starts the state from WRF-Chem's value at its first step. Free runs of both modes then carry their own; reset runs take WRF-Chem's at every step, as for every other state.

## Build and run

On Linux, install Git, GNU Make, GCC and GFortran, m4, Flex, Bison (with `yacc`), tcsh, Perl, the netCDF C and Fortran development libraries and `ncgen`, Python 3.12 with venv, and Rustup. For example, on Ubuntu 24.04 the system dependencies are available with the following command.

```sh
sudo apt-get install build-essential git gfortran m4 flex bison tcsh perl \
    libnetcdf-dev libnetcdff-dev netcdf-bin libhdf5-dev python3.12-venv
```

Clone EqWeFiC and enter the example directory. The first build needs internet access. Allow 8 GB of RAM and about 25 GB of disk (the WRF-Chem run writes 12 GB of per-step dumps before they are reduced to a 54 MB file).

```sh
git clone https://github.com/EarthSciML/EqWeFiC.git
cd EqWeFiC/examples/chem-column
rustup toolchain install 1.100.1 --profile minimal
make reference
make compare
make run
```

`make reference` fetches and builds the instrumented WRF-Chem and runs it. `make compare` builds the release `esm` CLI and EarthSciIntegrator's `run_plan`, builds the two cases, plans them, runs the WRF-Chem-rule free and reset runs (about 4 minutes each), and writes the comparison. `make run` runs the free runs of both modes. Running `make compare` again afterwards adds the tolerance runs to the comparison. `JOBS=16` allows 16 build jobs. `THREADS=16` (the default) runs the grouped gas-chemistry and ASTEM sub-step levels on 16 threads; it does not change results.

### Pins

The Makefile pins the release EarthSciASTDiff 0.9.7 (56acb7e8), and commits of EarthSciAST's main (1f6db6d7), of EarthSciIntegrator's main (93c59b5d) and of EarthSciDiscretizations. EarthSciIntegrator's commit is needed for `static_block_lu` ([EarthSciIntegrator #527](https://github.com/EarthSciML/EarthSciIntegrator/pull/527)), with which both modes factor the gas chemistry, and for the tolerance mode's `tolerance.first_step` ([EarthSciIntegrator #477](https://github.com/EarthSciML/EarthSciIntegrator/pull/477)); neither is in a release yet. EarthSciAST's commit is the one that EarthSciIntegrator pins there. The XLA compiler and the Julia runtime build from the same commits. `esm` and `run_plan` are both built against the pinned sources, as path patches, so the planner and the runner share one EarthSciAST.

**What was run at these pins.** Steps 200 to 204 of both modes, with the native runner (see "Settings of the tolerance mode" below) and with XLA (see "The runs with the XLA compiler"), and of the WRF-Chem-rule mode with Julia (see "The Julia runtime"). With the new settings the 430 steps of the tolerance mode's free and reset runs all complete, but they were not compared with WRF-Chem. The results of the 430-step runs, the Julia runs, the benchmark and the cost-accuracy curve were not made again: those in this file are from earlier pins, and those of the tolerance mode from its earlier settings, as each section says. The model has changed since as well: rain scavenging of the particles ([#115](https://github.com/EarthSciML/EqWeFiC/pull/115)) and the number fitted to each section's dry volume ([#116](https://github.com/EarthSciML/EqWeFiC/pull/116)).

`run_plan --serve` takes the array parameters that requests set as names given at load (`--array-parameters`, EarthSciIntegrator decision D265). `msrun.py` and `bench.py serve` derive them: every array value of a request that is not a state of the plan (22 names for either mode).

WRF-Chem is EqWeFiC's instrumented WRF v4.8.0, which writes a JSON dump around each chemistry process: branch `earthsciml-instrumented-chem170-example` of the ctessum-claude fork of WRF. It is the `earthsciml-instrumented-chem170` commit 57535398 that built the validation runs' `wrf.exe`, plus one commit that lists `module_esm_mesa_tape` in `chem/Makefile_org`, without which a clean build with KPP does not link. The build is serial GNU (`configure` option 32, no nesting) with `WRF_CHEM=1` and `WRF_KPP=1`. On a clean tree the first `compile` stops before KPP's code is generated, so the Makefile runs `compile` a second time. `wrf.exe` can crash in a library's exit handler after it prints `SUCCESS COMPLETE WRF`; the Makefile goes by that line.

## Outputs and comparison

| Command | Result |
| --- | --- |
| `make build` | Builds `.build/target/release/esm` and `.build/target/release/examples/run_plan` |
| `make reference` | Builds WRF-Chem, runs `ideal.exe` and `wrf.exe` in `.build/wrf-run` with one-minute history, and reduces the dumps to `.build/forcing.npz` |
| `make cases` | Builds the WRF-Chem-rule and tolerance cases in `.build/cases` |
| `make plan` | Plans each case twice, for steps 1–2 and for steps 3–430 |
| `make free-wrf-chem`, `make free-tolerance` | Free runs: `.build/runs/free-*/end_<step>.npz` |
| `make reset-wrf-chem`, `make reset-tolerance` | Reset runs: `.build/runs/reset-*/end_<step>.npz` |
| `make run` | Both free runs |
| `make compare` | Writes `.build/compare/report.txt`, CSV tables and figures in `.build/compare/figures` |
| `make build-xla` | Builds `.build/target-xla/release/examples/run_plan` with the `xla` feature (see XLA below) |
| `make COMPILER=xla free-wrf-chem`, and the other three runs | The same runs with every document built by XLA: `.build/runs-xla/*/end_<step>.npz` |
| `make compare-xla` | Compares the XLA runs with the native ones (`.build/compare-xla-native.txt`) and with WRF-Chem (`.build/compare-xla`) |
| `make bench` | Times WRF-Chem and the Rust and Julia runners on one thread (see Benchmark below): `.build/bench/out/bench.txt` and `bench.json` |
| `make clean` | Removes this example's `.build` |

**Forcing.** WRF-Chem dumps every chemistry process of every step (about 28 MB a step). `extract_forcing.py` keeps only what the drivers read, checks that each step's end state equals the history frame of that step, and writes `.build/forcing.npz`; the dumps are then deleted. The validation scripts read that file when `WRFCHEM_COLUMN_FORCING` is set.

**Steps 1 and 2.** WRF-Chem calls `dry_dep_driver` (vertical mixing, dry deposition and the concentration floors) only from the third step, so steps 1 and 2 have no mixing or deposition. Their plan comes from `first_steps.py`, which moves those operators into an `every` node that never fires.

**The runs.** Each run calls `validation/wrfchem-column/multistep/msrun.py` twice, with the steps-1–2 plan and then the main plan, through `run_plan --serve`, which loads the plan once and takes each step's start and forcing as values. A stopped run continues from its last finished step. The `esm run` command has no per-step values, so the example builds `run_plan` from the pinned EarthSciIntegrator.

**The comparison.** `compare.py` reports:

1. Free runs: ozone, nitric oxide, nitrogen dioxide, nitric acid, ammonia, sulfuric acid, hydrogen chloride and other gases (ppbv), and aerosol mass by species and by section, at the surface and over the column (air-mass weighted mean for gases, burden in µg m⁻² for aerosol), against WRF-Chem at every history time. The relative error is (ours − WRF-Chem) / max(|WRF-Chem|, 1e-3 × the largest |WRF-Chem| of the series).
2. Reset runs: each step's column error in units of WRF-Chem's own change over that step (`validation/wrfchem-column/multistep/metrics.py`), averaged over all steps with 95% moving-block bootstrap intervals, and per hour.
3. Gas-plus-particle totals: ammonia + ammonium, nitric acid + nitrate, sulfuric acid + sulfate, hydrogen chloride + chloride.

`viz/plot.py` draws the free-run time series, their relative errors and the reset-run errors per step.

## Results

### WRF-Chem rule

The gas chemistry runs KPP's Ros3, as WRF-Chem does (`ICNTRL(3) = 2`). Until 2026-12-19 this mode ran Rodas3; the results below are with Ros3, and the change is described after the reset table.

**Free run.** Over all 430 steps, the gases that do not trade with the particles stay within 5.6e-6 of WRF-Chem over the column (hydrogen peroxide; nitric oxide 5.0e-6, ozone 4.0e-6, hydroxyl 2.9e-6) and within 1.9e-4 at the surface (hydroxyl at minute 3, at a few parts in 10⁴ ppbv; nitric oxide 3.6e-5, nitrogen dioxide 1.6e-5, the others within 6.2e-6). The gases that trade with the particles differ by at most 3.0e-3 for nitric acid, 1.9e-2 for ammonia, 2.4e-3 for sulfuric acid and 4.7e-4 for hydrogen chloride over the column. The gas-plus-particle totals stay within 7.4e-5 at the surface and 1.8e-5 over the column. Most of the larger aerosol errors are in how a total is split between gas and particle. Surface nitrate, chloride and ammonium differ by up to 95%, 120% and 15% between minutes 160 and 280, when little of each is in the particles at the lowest level (0.04 µg/kg of nitrate at the end). Over the column, ammonium stays within 1.8e-2, chloride within 9.9e-4 and sulfate within 5.7e-5, while nitrate swings by up to 41% around minute 260. The dry aerosol mass of each section stays within 3.6e-2 over the column. These swings come and go rather than grow: at the end of the run every column burden is within 1e-2 of WRF-Chem's except nitrate's, described next.

**Column nitrate from minute to minute.** A one-minute value of the column's nitrate is a sample, not a trend. The comparison report's block "Column burdens from minute to minute" gives, for nitrate and ammonium over the last hour of each free run, the median change from one minute to the next, the range of the error over the last 30 minutes and the error of the 15-minute means at the end. In WRF-Chem's run the column nitrate changes by 3.2% a minute at the median. The WRF-Chem-rule free run moves as much in kind (3.1% a minute) but not minute by minute with it: over the last 30 minutes it is between 7.1% low and 9.8% high (7.9% high at minute 430), and its 15-minute mean is 1.1% high at the end, while the gas-plus-particle total (nitric acid + nitrate) stays within 6.3e-6 of WRF-Chem's over the column. At the earlier pins, before the model changes of [EqWeFiC #106](https://github.com/EarthSciML/EqWeFiC/pull/106) and [#107](https://github.com/EarthSciML/EqWeFiC/pull/107), the same block gave 2.8% a minute, −8.8% to +8.8% and +1.5%: runs that differ by changes far below these errors differ from one another in the minute-by-minute nitrate about as much as each differs from WRF-Chem. At those pins the tolerance mode, which converges the gas-particle exchange, moved by 0.83% a minute on the same forcing (see Tolerance below). The minute-to-minute movement therefore goes with the single ASTEM sub-step per level and step that WRF-Chem takes and the WRF-Chem rule copies.

**Reset runs.** The table gives the mean absolute column error per step, in units of WRF-Chem's change over the step, with 95% intervals.

| Quantity | Mean absolute error |
| --- | --- |
| ammonia | 1.4e-4 [8.7e-5, 2.0e-4] |
| nitric acid | 2.6e-5 [2.2e-5, 3.1e-5] |
| hydrogen chloride | 4.7e-4 [4.1e-4, 5.3e-4] |
| sulfuric acid | 2.3e-4 [1.8e-4, 2.8e-4] |
| sulfate | 1.7e-4 [1.6e-4, 1.8e-4] |
| nitrate | 1.3e-4 [9.7e-5, 1.7e-4] |
| ammonium | 1.6e-4 [1.1e-4, 2.2e-4] |
| chloride | 5.4e-4 [4.9e-4, 6.0e-4] |
| aerosol water | 3.5e-3 [2.7e-3, 4.4e-3] |
| ammonia + ammonium | 2.7e-5 [2.5e-5, 2.9e-5] |
| nitric acid + nitrate | 1.8e-5 [1.5e-5, 2.1e-5] |
| sulfuric acid + sulfate | 2.0e-4 [1.8e-4, 2.3e-4] |

The errors of ammonia, ammonium and nitrate rise about tenfold after step 300, and sulfuric acid's after step 230. Hydrogen chloride + chloride shows an error of one unit at steps 1 and 2. With no deposition in those steps the total only moves between gas and particle: WRF-Chem's column total changes by 1e-8 of itself through rounding, and ours does not change. That unit is a rounding-sized denominator, not a model difference. Without those two steps the total's mean error is 3.3e-4.

**The gas-chemistry method.** WRF-Chem's KPP runs Ros3 (`ICNTRL(3) = 2` in `chem/KPP/inc/kpp_ctrl_default.inc`). Until 2026-12-19 this mode ran Rodas3, which takes the same KPP step-size controller and tolerances but has a different error estimate. On the same date the runs began to take the two oxygen atoms, O(³P) and O(¹D), from WRF-Chem (see "Every state starts a step from a declared source" in `validation/wrfchem-column/README.md`). WRF-Chem keeps them from one chemistry step to the next outside its chem array; before, `validation/wrfchem-column/multistep/msrun.py` started them at every step from the case's fixed value, 1.1 to 5.8 times WRF-Chem's start of O(³P) at step 200 and 2.7 to 27 times at step 5.

With both changes, the gas errors fall (measured at the earlier pins, in [EqWeFiC #109](https://github.com/EarthSciML/EqWeFiC/pull/109); the comparison with Rodas3 has not been made again). Over steps 3–430, `validation/wrfchem-column/multistep/gasscore.py` gives each of the 64 gases' mean absolute column error per step (in units of WRF-Chem's change over the step). Against Rodas3 started from the fixed oxygen atoms, 60 of the 64 fall in the reset run, by 33% at the median: hydroxyl from 1.2e-3 to 8.6e-5, hydroperoxyl from 5.2e-4 to 8.4e-5, nitric oxide from 8.9e-4 to 1.4e-4, nitrogen dioxide from 7.0e-4 to 1.2e-4 and ozone from 4.6e-4 to 2.3e-4. In the free run 58 of 64 fall, by 33% at the median: ozone from 2.0e-2 to 1.3e-2, nitric oxide from 1.3e-3 to 1.8e-4 and hydroxyl from 1.4e-3 to 3.0e-4, while the gases that trade with the particles move with the gas-particle swings described above (sulfuric acid 0.25 to 0.28). Most of the gain needs both changes: with Rodas3, starting the oxygen atoms from WRF-Chem leaves the reset scores' median unchanged (50 of 64 fall, the largest by 43%); with Ros3 and the fixed start, 58 of 64 fell, by 6% at the median. The aerosol scores of the reset table hardly move.

Our Ros3 takes as many steps as WRF-Chem's. At steps 200–204, WRF-Chem's KPP takes 361.8 Rosenbrock steps per column step (346.6 accepted); ours takes 362.8 (347.4 accepted, 15.4 rejected; `make count`, below). Started from the case's fixed oxygen atoms instead of WRF-Chem's, Ros3 takes 1,276.6 (933.6 accepted, 343 rejected), because its error estimate rejects that start until the step is small: a reset step must start O(³P) and O(¹D) from WRF-Chem, as `msrun.py` and `bench.py requests` do. On one thread a later step takes 0.60 s (`make bench`, below), of which the gas chemistry is about 0.14 s.

### Tolerance

**Settings of the tolerance mode.** The settings changed on 2026-12-27. With the earlier ones the free run stopped at step 23, where MESA's entry solve (`mesa_entry`) did not converge, and on 47 columns of a 3D WRF-Chem run over the United States (one 600 s step from WRF-Chem's state) it did not converge in any. With the new ones all 47 run. The table adds the changes one after the other: instructions per column for steps 200 to 204 of the reset run on one thread, and the largest change of the end state against the row above, relative to each variable's largest value.

| Change | Script | Instructions (10⁹) | Largest change |
| --- | --- | --- | --- |
| earlier settings | | 6,511 | |
| absolute tolerance of `Aerosol.r` 1e-17 instead of 1e-20 mol/mol | `set_astem_abstol.py` | 2,352 | 2.0e-5 |
| one Jacobian and one factorization per step-doubling trial (`reuse_jacobian: "trial"`) | `set_tolerance_mode.py` | 1,650 | 5.7e-6 |
| MESA's Jacobian kept between sub-steps (`newton.chord: "subcycle"`) | `tolerance_schedule.py` | 1,507 | 1.3e-7 |
| pseudo-time continuation in `mesa_entry` and `mesa_solve`, and as `mesa_phase`'s fallback | `tolerance_schedule.py` | 1,531 | 3.8e-7 |
| `Rates.liquid_skip`, which has no effect in this mode, no longer held and located | `set_tolerance_mode.py` | 1,173 | 2.5e-6 |
| the stored aerosol water written once, after the last sub-step | `tolerance_schedule.py` | 1,056 | same bytes |
| `tolerance.first_step` 1 s, the first inner step of a leaf | `set_tolerance_mode.py` | 954 | 1.2e-6 |
| emissions, gas mixing and particle mixing in one leaf | `set_tolerance_mixing.py` | 945 | 2.2e-2 (`OLEI`), and 1.4e-1 in `Mesa.e_salt` |

The first seven rows were measured with EarthSciAST 0.23.0 and the last two with EarthSciAST 0.23.1 and EarthSciIntegrator 845359cc, all on Intel Xeon Gold 6248. Those versions alone give the same bytes in both modes; they take 1.3% fewer instructions in the tolerance mode (1,042 instead of 1,056) and 1.0% more in the WRF-Chem-rule mode. The one leaf changes a result by design: emitted gases in the lowest level move by up to 2.2%, because they are now mixed upward while they are emitted, and the salts MESA holds (`Mesa.e_salt`) move by up to 14% of their largest value; the median variable that changes moves by 1.3e-3. That change is the error of the separate steps. Against the same five steps with emissions and mixing resolved much more finely (the leaf at a relative tolerance of 1e-8), the end states are off by:

| Form | Median of 71 variables | `OLEI` | `NO` | `NH3` | `SO2` | `Mesa.e_salt` |
| --- | --- | --- | --- | --- | --- | --- |
| separate steps (before) | 1.3e-3 | 2.2e-2 | 1.2e-2 | 7.7e-3 | 7.2e-3 | 1.4e-1 |
| one leaf at 1e-5 (now) | 5.8e-8 | 1.2e-6 | 6.7e-7 | 4.4e-7 | 4.1e-7 | 2.1e-7 |
| the separate steps, in 64 sub-steps | 2.1e-5 | 3.8e-4 | 2.2e-4 | 1.4e-4 | 1.3e-4 | 5.3e-5 |
| the separate steps, in 256 sub-steps | 5.3e-6 | 9.5e-5 | 5.4e-5 | 3.4e-5 | 3.2e-5 | 1.3e-5 |

The separate steps approach the leaf's result as they are made smaller, four times closer with four times the sub-steps, so the reference does not depend on the leaf's own method.

- *Emissions and mixing in one leaf* (`set_tolerance_mixing.py`). Before, the emissions of the whole chemistry step were added first and one theta step then mixed them, as WRF-Chem does. With a 600 s step that drove ammonia below zero in the lowest level of a real column. Now Rodas3 advances emissions, gas mixing and particle mixing together and chooses its steps from its error estimate. The deposition velocity of the particles stays frozen, but over each of these steps instead of over the whole chemistry step, and the error estimate does not see the error of holding it. That error is of first order in the leaf's step. On the 47 real columns, one step at 1e-5 with and without the freeze differs by 2.7e-8 in the median variable and by at most 2.5e-4 (`NH3`), no more than a decade of the leaf's tolerance changes. Without the freeze the leaf failed in one column at 1e-2 and took 4 to 10 times as long. Steps 1 and 2, in which WRF-Chem does not mix, keep a separate emissions step.
- *The relative tolerance* of 1e-5 is a choice, not a limit of the method: on the 47 real columns 1e-2 takes about a quarter fewer instructions (measured with a development build, EarthSciIntegrator fde0ee2c and EarthSciAST be0d4e908, as was the comparison with and without the freeze above).

**The results below are from the earlier settings.** They were made on 2026-12-24 with EarthSciIntegrator d7038da4, EarthSciAST 189dd8fa and EarthSciASTDiff 0.9.5, with the gas chemistry per level (see "The gas chemistry per level" below). The tolerance rows of Benchmark and the first cost-accuracy curve are from still earlier pins and are marked so there.

All 430 steps of both tolerance runs converged, including the steps that failed in earlier versions of this mode (free step 351 and reset steps 35 and 368 in particle mixing; reset steps 1, 7 and 35 and free step 18 in MESA). This mode has no fallback for MESA, so every MESA solve converged on its first attempt. On the steps checked in [EqWeFiC #97](https://github.com/EarthSciML/EqWeFiC/pull/97), its results agree to 9e-10 (median relative difference) with an earlier formulation that left out the shared-ion limits and needed a ladder of fallback solves, well inside the 1e-5 tolerance of the time integration. The tolerance mode is converged and WRF-Chem's ASTEM step is not, so it is not expected to match WRF-Chem, and the differences below come from that.

**Free run.** Gases that do not trade with the particles stay within 2.3e-4 of WRF-Chem over the column, and ozone within 3.1e-6. The largest of these differences is nitric oxide in the first few minutes. Over the column, the gases that trade with the particles differ by at most 3.3e-2 for ammonia, 9.2e-3 for sulfuric acid, 5.0e-3 for nitric acid and 1.3e-3 for hydrogen chloride. Unlike the WRF-Chem-rule run, these differences have a sign that persists. At the end of the run, ammonia is 2.7% lower than WRF-Chem's and sulfuric acid 0.5% lower.

The differences are in how each total is split between gas and particle. Over the column, nitrate is 35% higher than WRF-Chem's at the end (49% at most, at minute 371) and ammonium is 2.4% higher. Chloride stays within 2.8e-3 and sulfate within 1.8e-4. At the surface, where little nitrate and chloride is in the particles, they differ by up to 220% and 110% in the first hour; at the end, surface nitrate is 11% lower and chloride 79% lower (0.04 and 0.0003 µg/kg in WRF-Chem). Aerosol water is within 1.4e-2 over the column. The dry mass of each size section is within 9.1e-2 over the column, and the total dry mass is within 4.2e-3.

The gas-plus-particle totals stay within 2.8e-4 over the column (ammonia + ammonium; the others within 5.1e-5) and within 4.7e-4 at the surface. That is more than in the WRF-Chem-rule run (1.7e-5) and is consistent with the different split. Gas and particles deposit at different rates, so with less ammonia in the gas, less is deposited and the total stays higher.

**Reset runs.** The table gives the mean absolute column error per step, in units of WRF-Chem's change over the step, with 95% intervals. The WRF-Chem-rule column is from the table above.

*Tolerance mode in this table: the settings before 2026-12-27, not the present ones (see "Settings of the tolerance mode").*

| Quantity | Tolerance | WRF-Chem rule |
| --- | --- | --- |
| ammonia | 0.70 [0.63, 0.79] | 1.4e-4 |
| nitric acid | 0.12 [0.10, 0.14] | 2.6e-5 |
| hydrogen chloride | 0.21 [0.19, 0.23] | 4.7e-4 |
| sulfuric acid | 3.5e-4 [3.0e-4, 4.2e-4] | 2.3e-4 |
| sulfate | 2.3e-4 [2.1e-4, 2.5e-4] | 1.7e-4 |
| nitrate | 1.3 [1.1, 1.5] | 1.3e-4 |
| ammonium | 0.92 [0.86, 0.99] | 1.6e-4 |
| chloride | 0.44 [0.39, 0.48] | 5.4e-4 |
| aerosol water | 2.1 [2.0, 2.3] | 3.5e-3 |
| ammonia + ammonium | 2.7e-5 [2.5e-5, 3.0e-5] | 2.7e-5 |
| nitric acid + nitrate | 2.6e-5 [2.1e-5, 3.0e-5] | 1.8e-5 |
| sulfuric acid + sulfate | 2.9e-4 [2.5e-4, 3.4e-4] | 2.0e-4 |

In a single step, the converged gas-particle exchange of ammonia, nitric acid, hydrogen chloride and their particle forms differs from WRF-Chem's by about as much as WRF-Chem's whole change over the step. Ammonia, ammonium and nitrate grow from 0.15–0.6 of a step change in the first hour to 1.3–3.2 in the last. Sulfuric acid and sulfate condense without going back to the gas, and they stay as close to WRF-Chem as in the WRF-Chem-rule mode. The gas-plus-particle totals are as close as in the WRF-Chem-rule mode, because the split does not change them within a step. Hydrogen chloride + chloride scores one unit at steps 1 and 2 for the same rounding reason as in the WRF-Chem-rule mode. Without those two steps, its mean error is 3.3e-4.

The free run stays much closer to WRF-Chem than these per-step scores suggest. A step's change is small next to the amount present, and both models move the split towards the gas-particle balance of the current totals, which probably keeps a split difference from piling up from step to step.

**The gas chemistry per level.** Until 2026-12-24 this mode's gas chemistry took one sequence of steps for the whole column, chosen from the column's error. A cell's result then depended on the other cells and on how many there were. Now each level takes its own steps from its own error (`set_gaschem_groups.py`), as the WRF-Chem-rule mode already did. The method, its tolerances and its first step are unchanged.

- *Independence of the domain.* Columns that start from different steps were stacked, without exchange between them, and solved together at step 200. The bottom column has the bits of the same column solved alone, with one, three or fifteen others above it, and each of the next three has the same bits whatever the number of columns. With one sequence of steps for the domain neither held. (Emissions and deposition act on the bottom column only in this set-up, so the upper ones have no single run to compare with.)
- *Size of the change.* Over steps 200 to 204 the largest change is 6.4e-5 in a gas and 1.2e-5 in the aerosol (in the measure of the cost-accuracy curve). In the gases the new results are nearer to a tight reference: 7.3e-5 against 1.1e-4 at most, 2.4e-6 against 4.5e-6 in the root mean square. The aerosol's difference from the reference is unchanged.
- *Over the whole runs.* The reset scores above change in the last printed digit or not at all, and so do the free run's errors over the column, except for calcium, of which there is almost none. The largest error of surface chloride in the first hour, when the particles hold almost none, is 110% now and was 290% with one sequence of steps. Counting the steps in which some value of the end state moves by more than a threshold, relative to its variable's largest value (a gas relative to at least 1 molecule cm-3, its absolute tolerance, since the integrator is not asked to resolve less): 35 of 430 reset steps move by more than 1e-4 and 64 of 430 free steps by more than 1e-3. For scale, tightening the earlier configuration's aerosol tolerance from 1e-5 to 1e-6 moves 28 and 56. (Without that floor every step counts, because gases that are nearly absent here, such as LIM and API at 3e-21 ppmv or less, change by large factors.)
- *Which is nearer the converged answer.* The 52 reset steps from step 3 on in which the two configurations differ from each other or from the 1e-6 run were run again with a tight reference (gas chemistry 1e-8, aerosol 1e-7). In the 12 of them within the first 15 steps only gases differ, dinitrogen pentoxide and the species NAP most; the new configuration is nearer in all 12, at 6.2e-5 to 1.4e-4 against 1.8e-4 to 5.3e-4. In the other 40 the water of single cells differs: 24 of them are off the reference by more than 1e-4 in the new configuration and 27 in the earlier one. That is no difference between the two. From three starts each, perturbed by up to 4 units in the last place, the water changes in 24 of the 40 steps in the new configuration and 22 in the earlier one, in section 6 at levels 15 to 17, where the particle ends wet or dry, and in one step in section 1 at level 15. Counting all four starts, 89 of 160 runs are off the reference in the new configuration and 94 of 160 in the earlier one. In sections 1 and 2 the same cells are off the reference in both configurations and from every start, but for that one step.
- *One value at step 201.* Ammonium in size section 8 at level 4 ends at 1.7613e-15 or at 1.4554e-15 mol/mol, depending on differences at rounding level in the start of the step. That is 6.8e-4 of that variable's largest value in the column and 17% of the value itself. A run at tighter tolerances gives the first value. Of 15 starts of this mode, unperturbed or perturbed at rounding level, one gave the second; with one sequence of steps for the column none of 15 did, which is too few to say that grouping makes it likelier. It arises in the aerosol's sub-steps, which this change does not touch, and is followed up in EarthSciIntegrator [#404](https://github.com/EarthSciML/EarthSciIntegrator/issues/404).

## Cost

Times are wall-clock times on Intel Xeon Gold 6248 nodes (2.5 GHz, 40 cores), 16 cores of a node that other jobs shared, with `JOBS=16` and `THREADS=16`, on 2026-12-21 with that day's pins (EarthSciAST 47cd7877b, EarthSciIntegrator 331750e1). The build is a clean build of the pinned sources (the Rust crates fetched before). WRF-Chem and its reduction to `forcing.npz` were not run again: the pins do not change them, and this table reuses the reference run of the existing build. The tolerance runs stopped at step 23 at those pins, so their rows are those of the runs of 2026-12-24 with EarthSciIntegrator d7038da4 (see Tolerance), both on one node at the same time, 16 cores each.

*Tolerance mode in this table: the settings before 2026-12-27, not the present ones (see "Settings of the tolerance mode").*

| Stage | Time | Peak memory |
| --- | --- | --- |
| Build `esm` and `run_plan` | 22:19 | 4.0 GB |
| Build the two cases | 4:54 | 0.4 GB |
| Plan the two cases (two plans each) | 4:01 | 1.6 GB |
| Free run, WRF-Chem rule | 4:07 (0.57 s a step) | 2.8 GB |
| Reset run, WRF-Chem rule | 4:06 | 2.8 GB |
| Compare and plots (WRF-Chem-rule runs only) | 0:32 | 0.3 GB |
| Free run, tolerance (EarthSciIntegrator d7038da4) | 2:51:07 (24 s a step on average, at most 108 s) | 4.9 GB |
| Reset run, tolerance (EarthSciIntegrator d7038da4) | 3:05:03 (26 s a step on average, at most 40 s) | 5.0 GB |

## The runs with the XLA compiler

The same plans can run with every document built by EarthSciAST's XLA compiler instead of its native one: `run_plan --compiler xla`, on the same host stepper (the plans' splitting, solves and sub-steps are unchanged; only each document's right-hand side, Jacobian and residual programs are compiled by XLA). `make COMPILER=xla <run>` runs any of the four runs this way into `.build/runs-xla`, from the same cases and plans; the native targets are unchanged.

**At the present pins** both modes' plans load, and steps 200 to 204 of the reset requests were run with XLA and compared with the native runner. Relative to each variable's largest value, the WRF-Chem-rule mode differs by at most 2.5e-11 (`LIM`) and the tolerance mode by at most 2.5e-7 (the aerosol's water), then 8.9e-8 (MESA's solid salts). On one thread of a Xeon Gold 6248 a later WRF-Chem-rule step took 3.5 to 4.1 s and a tolerance step 362 to 444 s, after a first step of 168 and 605 s that includes the load.

**With EarthSciAST 0.23.1 and EarthSciIntegrator 845359cc** the same five steps were run with XLA and with the native runner, on a Xeon Gold 6248. The largest differences over the five steps:

| Mode | Relative to the variable's largest value | In the gas chemistry's own measure |
| --- | --- | --- |
| WRF-Chem rule | 8.5e-6 (`ISOPO2`); every other variable within 2.1e-7 | 1.3e-7 of the allowed error (`OH`); `ISOPO2` 1.2e-8 |
| tolerance, with the new settings | 6.7e-7 (`ISOPO2`); every other variable within 2.5e-7 | 1.7e-4 (`HNO3`, level 44); `ISOPO2` 9.5e-10 |

`ISOPO2`, an isoprene peroxide, is at most 0.0014 molecules cm-3 in this column, far below the gas chemistry's absolute tolerance of 1. The second measure is the difference divided by the error the solver allows, absolute tolerance + relative tolerance x value (1 molecule cm-3 and 1e-3), over the gases at every level. A WRF-Chem-rule step took about 10 s on 4 threads and a tolerance step 218 to 252 s on 12, after a first step of 181 and 477 s that includes the load. At the pins of 2026-12-21 (EarthSciAST 47cd7877b, EarthSciIntegrator 331750e1) the XLA runner refused these plans at a land-use table of the biogenic emissions; since EarthSciAST 0.23.1 it accepts them with the example unchanged. The 430-step results below are from still earlier pins and, in the tolerance mode, from the earlier settings.

```sh
make build-xla                      # once: fetch xla_extension and build the XLA run_plan
make COMPILER=xla free-wrf-chem reset-wrf-chem
make compare-xla
```

**Build.** `make build-xla` fetches EarthSciAST's prebuilt `xla_extension` 0.11.0 (CPU, about 150 MB, checked against its SHA-256 by EarthSciAST's `scripts/fetch-xla-extension.sh`) into `.build/xla` and builds `run_plan` with EarthSciIntegrator's `xla` feature into `.build/target-xla`, from its own pins (`XLA_AST_REV`, `XLA_INTEGRATOR_REV`), today the native pins: they include [EarthSciAST #1064](https://github.com/EarthSciML/EarthSciAST/pull/1064), which lowers recurrence sweeps in the XLA emitter (the map document's `Tiny.g_seq`) and fixes a branch join that made the ASTEM Jacobian a 1.3 GB XLA program, and [EarthSciIntegrator #251](https://github.com/EarthSciML/EarthSciIntegrator/pull/251), which adds `run_plan --compiler` (decision D237). The `xla` crate generates its bindings with libclang: install `libclang-dev` (Ubuntu) or set `LIBCLANG_PATH` to the directory of `libclang.so`. The build took 11–13 minutes with `JOBS=16` and 3.9 GB of memory at the earlier pins, and 19 minutes at these. The run wrapper `.build/run_plan_threads_xla` puts `xla_extension`'s library on `LD_LIBRARY_PATH`.

**Comparison.** `make compare-xla` writes `.build/compare-xla-native.txt` (`compare_compilers.py`: each step's end state against the native run's, bitwise or not, with the largest relative difference) and runs `compare.py` and `viz/plot.py` on the XLA runs into `.build/compare-xla`.

**Results.** No step of any run is bitwise identical to the native run. XLA evaluates the same operations in the same order, but some of its arithmetic rounds differently:

- XLA's `exp` and `tanh` are its own approximations, not the C library's: on 4000 random arguments, `exp` differed from the native result in 75 (by one unit in the last place) and `tanh` in about 1200 (by up to 7 units).
- XLA contracts a multiply followed by an add into one fused multiply-add where the processor has one, rounding once instead of twice (265 of 4000 differed by one unit).
- Logarithms, powers, square roots, division, sine and sums of eight terms agreed bit for bit.

`XLA_FLAGS=--xla_cpu_max_isa=AVX` (no fused multiply-add) removes the second cause but not the first, so the runs with it are not bitwise identical either. Chemistry rate constants go through `exp`, so every step differs in the last bits.

- **Reset runs, WRF-Chem rule** (430 steps): every quantity whose column maximum is at least 1e-12 agrees with the native run to 1e-10 of that maximum (the largest, 1.0e-10, is the organic peroxy radical at step 402). The only larger differences, up to 2e-6 of the maximum, are in isoprene nitrates and peroxides at 1e-17 ppmv, below the gas chemistry's absolute tolerance. The scores against WRF-Chem (`compare.py`) are the native run's to every printed digit. With `--xla_cpu_max_isa=AVX` (on an AMD EPYC 7713 node) the largest difference is 9.4e-11.
- **Free run, WRF-Chem rule** (430 steps): the end states agree to about 1e-14 of each field's maximum for the first 90 steps. From step 95 the difference grows about tenfold every four steps, first in the aerosol water and hysteresis water, until by step 160 it is as large as the free run's own differences from WRF-Chem: up to 1.8e-1 of the aerosol water's maximum, 1.6e-2 of ammonia's and 2.6e-3 of nitric acid's; ozone stays within 1e-7. The free run with `--xla_cpu_max_isa=AVX` differs from the default XLA run by as much, though the two differ only in fused multiply-adds. The free WRF-Chem-rule run therefore amplifies a difference in the last bit to this size: the swings of the gas-particle split described under Results above are as large as what rounding alone produces. Against WRF-Chem the XLA free run scores like the native one (column ammonia within 2.1e-2, against 2.3e-2; surface nitrate's largest relative error 0.92, against 0.98), with the swings at other times.
- **Tolerance runs** (the first 20 steps of the reset run and the first 3 of the free run): the largest difference from the native run is 2.5e-6 of a quantity's column maximum (hydrogen chloride at reset step 7), inside the 1e-5 relative tolerance of the time integration: a difference in the last bit can change which ASTEM sub-steps the error control accepts. The full 430-step runs were not made (see Cost).

**Cost.** Each document is compiled by XLA when the plan loads, which takes 3.5–4 minutes per plan against about 15 s for the native build (the ASTEM Jacobian, 62,000 tape instructions, takes about 110 s of it). On Xeon Gold 6248 nodes (16 threads, sharing the node with other jobs), a WRF-Chem-rule step takes 6.3 s against 1.0 s for the native run, and each of the two runs 53 minutes against 8. A run's peak memory is 13 GB against 5.0 GB. XLA compiles for the processor it runs on, so its results also differ in the last bits between processors (the Xeon's AVX-512 and the AMD EPYC 7713's AVX2), though not between runs on one. A tolerance-mode step takes 50–60 minutes on AMD EPYC 7713 nodes (16 threads, several runs to a node) against 80–95 s for the native run, so a 430-step tolerance run would take about 16 days. The time goes to the documents evaluated at single cells: EarthSciAST builds programs over a run-time list of cells (cell and lane programs) only with its native compiler, so with XLA each such evaluation runs the document over the whole column. In three WRF-Chem-rule steps the document evaluations took 167 s (summed over threads) against 12.5 s; 105 s of it was MESA's right-hand side, evaluated 8,981 times at single cells, each a whole-column XLA evaluation of 11.7 ms, which the native run served in 273 calls of its cell program, several cells a call, in 0.45 s. In tolerance mode the adaptive ASTEM and MESA solves evaluate at cells far more often: in three steps, 57,000 ASTEM Jacobians at single cells took 1.6 s each over the whole column (16 at a time), against 17 ms each for the native cell program.

## The Julia runtime

EarthSciIntegrator's Julia runtime runs the same plans: its `tools/run_plan.jl`, with every derived document built by EarthSciAST.jl's native compiler. It answers `msrun.py`'s requests as Rust's `run_plan --serve` does, so the runs are the same as above with another `RUN_PLAN`.

**At the present pins the Julia runner loads the WRF-Chem-rule plan and runs steps 200 to 204 of the reset requests.** Every variable is within 1.8e-14 of the native runner's, relative to its largest value. Loading and the first step with its compilation took 783 s, each later step 0.4 s (one thread, Xeon Gold 6248). The tolerance mode was not run in Julia at these pins.

**At the pins of 2026-12-21 (EarthSciAST 47cd7877b, EarthSciIntegrator 331750e1) the Julia runner loads the tolerance plan and completes a step, slowly; with EarthSciIntegrator 845359cc it stops at the first evaluation of the emissions and mixing leaf.** That needs [EarthSciIntegrator #520](https://github.com/EarthSciML/EarthSciIntegrator/pull/520). With that repair on the pinned commit, and EarthSciAST 0.23.0, the new settings ran in Julia on four columns of the 3D WRF-Chem run. An earlier version of this file said that it could not load the plans; a run on 2026-12-24 (one thread, Xeon Gold 6248, EarthSciAST at the pin 47cd7877, EarthSciIntegrator main d7038da4) shows otherwise: the plan loaded in 509 s with a peak of 6.4 GB, and step 200 took 5,227 s with its compilation. Two of the aerosol's Jacobian documents (`astem.split_jacobian` and `mesa.split_jacobian`) are evaluated over the whole domain for every level there. With EarthSciAST's main of that day (e6d308e0) they are not: the load took 547 s, step 200 took 2,058 s with its compilation and each later step 822 s. The end states agree with the Rust runner's to 6.1e-6 or better at steps 200 and 202 to 204; step 201 has the value described under Tolerance. The WRF-Chem-rule plans were not run again at these pins. Everything below in this section is from the earlier Julia pins (EarthSciIntegrator a2175906, EarthSciAST a93eda87), made while the WRF-Chem-rule gas chemistry ran Rodas3 with the oxygen atoms started from the case's fixed value (see "The gas-chemistry method" above); the native numbers it quotes are those of those runs.

**Requirements.** Julia 1.13.3 (for example `juliaup add 1.13.3`; the manifest was resolved with it) in addition to the above, and about 9 GB of RAM per run. The environment goes in `.build/julia-env`, with a depot of its own in `.build/julia-depot` (about 0.7 GB), so it does not touch `~/.julia`.

```sh
make julia-env              # JULIA=<julia command> if `julia` is not 1.13.3
make julia-run              # the WRF-Chem-rule free and reset runs, in .build/runs-julia
make julia-compare          # needs the Rust WRF-Chem-rule runs too
```

`make julia-free-tolerance` and `make julia-reset-tolerance` run the tolerance mode; see the cost below before starting them. After a change of the Julia pins, `make julia-clean` removes the Julia sources, environment and depot.

**Pins.** `julia/Project.toml` and `julia/Manifest.toml` pin the registered packages. The Makefile pins the two sources (`JL_INTEGRATOR_REV`, `JL_AST_REV`) at the native pins, which include [EarthSciIntegrator #253](https://github.com/EarthSciML/EarthSciIntegrator/pull/253), which adds the Julia `run_plan --serve` and the Julia `newton.chord` and `tolerance.reuse_jacobian` that the tolerance plan uses, and [EarthSciAST #1066](https://github.com/EarthSciML/EarthSciAST/pull/1066), whose fixes the native compiler needs to build the column's documents. EarthSciASTDiff is the Rust runs' pin.

**Outputs.**

| Command | Result |
| --- | --- |
| `make julia-env` | `.build/julia-env` and `.build/julia_run_plan`, the command `msrun.py` runs |
| `make julia-free-wrf-chem`, `make julia-free-tolerance` | Free runs: `.build/runs-julia/free-*/end_<step>.npz` |
| `make julia-reset-wrf-chem`, `make julia-reset-tolerance` | Reset runs: `.build/runs-julia/reset-*/end_<step>.npz` |
| `make julia-run` | Both WRF-Chem-rule runs |
| `make julia-compare` | `compare.py`'s report on the Julia runs in `.build/compare-julia`, and `.build/compare-julia/runtimes.txt`, the largest difference from the Rust runs per group of quantities |

`compare_runtimes.py` takes the relative difference of every value at every step, |Julia − Rust| / max(|Rust|, f × the largest |Rust| of that quantity at that step), with f = 1e-3 (the scale `compare.py` uses for errors against WRF-Chem) and f = 1e-9.

### Results

Both WRF-Chem-rule runs completed all 430 steps (with the Julia pins before the last two EarthSciIntegrator commits, which change no result: the pinned head reproduces the first six free-run steps bit for bit).

**Reset runs.** Every step starts from WRF-Chem's state, so each step compares the two runtimes directly. Over all 430 steps, every aerosol quantity agrees with the Rust run to 5e-11 (relative, f = 1e-9) and the gases to 4e-5, except two isoprene nitrate species (ISOPN and ISOPP) at the surface, where they are about 1e-22 mol/mol, a millionth of their value aloft; there they differ by up to 1.2. `compare.py`'s reset-run scores against WRF-Chem are the same as the Rust run's to every printed digit.

**Free run.** The two runtimes agree to rounding (2e-10 for the aerosol) up to step 100. From there the difference grows about tenfold every eight steps, starting in section 3's particles at the lowest levels, where the gas-particle split of nitrate, ammonium and chloride is very sensitive to its start (the same swings as against WRF-Chem above). It reaches 1e-3 at step 140 and order one by step 250, in the gas-particle split and the hysteresis water of single cells. This is the free run amplifying rounding differences, not a difference between the runtimes' models: each step of the reset runs agrees to 1e-11. Against WRF-Chem, the Julia free run's largest errors are the same size as the Rust run's: over the column, nitrate 0.45 (Rust 0.38), ammonium 0.020 (0.021), ammonia 0.021 (0.023), nitric acid 4.1e-3 (4.8e-3); the gas-plus-particle totals within 2.0e-5 over the column (Rust 1.2e-5) and 9.7e-5 at the surface (Rust 7.2e-5).

**Tolerance.** The tolerance plans load and run, but a step is too slow to finish: the first free step had not finished after 4 hours 45 minutes (Rust: 96 s on 16 threads, about 5 minutes on one). No tolerance step was compared.

### Cost

On the same nodes, with 16 threads:

| Stage | Julia | Rust |
| --- | --- | --- |
| `make julia-env` from an empty depot | 7:30 (fetch, install, precompile) | — |
| Load a plan (native builds of every document) | 14 minutes (steps-1–2 plan and main plan each) | 13 s |
| First run after a load (compilation) | 7 minutes | — |
| WRF-Chem-rule step | 21 s (31–39 s with the earlier pin used for the full runs) | 1.0 s (1.9 s on one thread) |
| WRF-Chem-rule run, 430 steps | 5:20 (earlier pin; about 3 hours at 21 s a step) | 8:03 |
| Peak memory | 10 GB | 5 GB |

The time goes mostly to the grouped ASTEM subcycle. Each of its groups (one level) evaluates its documents over the whole column, because EarthSciAST's native compiler builds no cell programs for them: `Geo.alpha_p`, a vertical flux divergence, reads neighbouring levels (in `astem.rhs`, `mesa.residual` and `water_diag.map`); `nonvol.rhs` reads a state on no index set; and `mesa.jacobian` has a whole-domain observed that reads a per-level array. The Julia runtime also runs the groups one after another where Rust runs them on threads and batches them.

## Benchmark

`make bench` times, on one thread, what a 60 s chemistry step of this column costs WRF-Chem and each runner of our column, and prints the ratio. It needs what `make compare` builds (WRF-Chem and its run, the WRF-Chem-rule case and plan, `run_plan`) and, for the Julia runner, what `make julia-env` builds; it builds whatever of these is missing.

```sh
make bench                                   # WRF-Chem, then the Rust and the Julia runner
make bench BENCH_RUNNERS=rust                # without the Julia runner (about 30 minutes less)
make bench BENCH_TOLERANCE=1                 # also one tolerance-mode step with the Rust runner
```

**WRF-Chem.** The example's `wrf.exe` runs all 430 steps without its JSON dumps (`ESM_DUMP` unset) and with one history frame, in copies of the run directory's inputs under `BENCH_OUT/wrf`: once as it is, and once each with `gaschem_onoff`, `aerchem_onoff` and `vertmix_onoff` set to 0 in the namelist. The four runs are made `BENCH_WRF_REPEAT` times in turn (2 by default). A run's time per step is the mean over its steps after step 10 (the first steps read the inputs and warm up) of each step's shortest time over the repeats, from WRF's own `Timing for main` lines: every repeat of a step does the same work, and other programs on the machine only add to it. The table also gives each repeat's own mean. A process's time is the difference between the run as it is and the run without it, divided by the number of columns (the domain is 2 × 2 columns of 59 levels). There is no run without any chemistry to subtract from, since WRF-Chem aborts with `chem_opt = 0`. The processes are those our column computes: gas chemistry (CBM-Z through KPP's Rosenbrock solver), the MOSAIC aerosol, and vertical mixing with dry deposition. Photolysis and aerosol optics are not counted, since our column reads the photolysis rates as input. Every `make bench` times WRF-Chem as well, into `BENCH_OUT/wrf`, so that the ratios compare runs on one machine at one time (the same run differed by 5–15% between busy nodes of one cluster); `BENCH_WRF=<directory>` reuses the `wrf.json` of an earlier run instead. `WRF_EXEC` is a command prefix for `wrf.exe`, for example `WRF_EXEC='apptainer exec <image>'` when WRF-Chem was built in a container. As in `make reference`, the line `SUCCESS COMPLETE WRF` decides whether a run completed, since `wrf.exe` can crash in a library's exit handler after it has finished.

**The runners.** Each runner loads the WRF-Chem-rule plan once and runs steps `BENCH_STEPS` (200 to 204 by default) of the reset run, each started from WRF-Chem's state at that step, through `run_plan --serve` (the requests are the ones `msrun.py` sends, written by `bench.py requests` into `BENCH_OUT/requests`). The times are the runners' own: the load time (building every document of the plan), and for each step the run time, which includes writing its end state to `BENCH_OUT/<runner>-<mode>/out_<step>.json` but not the evaluation of its initial state (reported apart in `result.json`). The first step includes what a runner compiles or sets up on first use, so the table gives it apart from the mean of the later steps. The ratio to WRF-Chem is a later step's time over WRF-Chem's total per column and step. `BENCH_TOLERANCE=<n>` adds the first `n` of those steps in tolerance mode, with the Rust runner only (a Julia tolerance step takes hours on one thread).

**One thread.** The Rust runner runs as `run_plan --threads 1` and the Julia runner as `julia -t 1 tools/run_plan.jl --threads 1`; `julia/bench_threads.jl`, loaded first, prints Julia's thread counts and the BLAS thread count, which the table repeats. Every runner runs with `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `RAYON_NUM_THREADS` and `JULIA_NUM_THREADS` set to 1, and the table lists them. WRF-Chem is the serial build. Other programs on the machine slow the timed programs down, through the memory and caches they share, by a few percent on a quiet node and by 10% or more on a busy one, so a small difference is best measured before and after in one job, more than once. For the same reason the vertical mixing, a difference of about 4 ms between two runs of about 110 ms, is known to about ±0.5 ms per column.

**Other checkouts.** By default the runners are the example's pins: the Rust runner is `.build/target/release/examples/run_plan` and the Julia runner runs in `.build/julia-env`. To time other checkouts of EarthSciIntegrator, EarthSciAST and EarthSciASTDiff, give their directories:

```sh
make bench INTEGRATOR_DIR=$HOME/src/EarthSciIntegrator AST_DIR=$HOME/src/EarthSciAST BENCH_OUT=.build/bench/my-branch
make bench BENCH_RUNNERS=julia JL_AST_DIR=$HOME/src/EarthSciAST-julia BENCH_OUT=.build/bench/my-julia-branch
```

`INTEGRATOR_DIR`, `AST_DIR` and `ASTDIFF_DIR` set the sources of both runners, and `JL_INTEGRATOR_DIR`, `JL_AST_DIR` and `JL_ASTDIFF_DIR` those of the Julia runner alone. A repository not given is the example's pin of it. With any of the three set, `bench-build-run-plan.sh` builds `run_plan` into `.build/bench/build/rust` from a copy of EarthSciIntegrator's Rust workspace, with the given EarthSciAST and EarthSciASTDiff as path patches, so nothing is written into the checkouts; and `bench.py julia-env` writes a Julia environment in `.build/bench/build/julia-env` whose three path packages are the given directories and whose registered packages are those of `julia/Manifest.toml`, resolved again if the checkouts need it. Both are brought up to date at every `make bench`. `BENCH_RUN_PLAN=<run_plan>` uses a `run_plan` already built from the given checkouts instead of building one. The table and `bench.json` record each checkout's commit and how many of its files differ from that commit. Each run writes into `BENCH_OUT` (`.build/bench/out` by default): give each run its own to keep it.

**Output.** The table goes to the terminal and to `BENCH_OUT/bench.txt`, and everything behind it (each run's and each step's times, the commands, the thread settings, the checkouts, the machine) to `BENCH_OUT/bench.json`. `bench.py compare` sets two runs side by side, with the ratio of their later steps, and compares each step's end state between them (the same bits, or the largest relative difference among values at least 1e-3 of their variable's largest):

```sh
.build/venv/bin/python bench.py compare .build/bench/out/bench.json .build/bench/my-branch/bench.json
```

**Adding a runner.** A runner is a name in `BENCH_RUNNERS` with three Make variables: `BENCH_CMD_<name>`, a command that speaks `run_plan --serve` on one thread (`bench.py serve` adds `--serve <plan>`); `BENCH_DEPS_<name>`, what it needs built; and `BENCH_REPOS_<name>`, the checkouts it is built from. `bench.py serve` takes any plan and labels its rows with a runner and a mode, so a sweep over tolerance-mode plans adds one row per plan.

**Cost.** On a Xeon Gold 6248 node (one thread for the timed parts, `JOBS=4` for builds):

*Tolerance mode in this table: the settings before 2026-12-27, not the present ones (see "Settings of the tolerance mode").*

| Part | Time |
| --- | --- |
| WRF-Chem: the four runs, twice (each run 30–60 s) | 6:30 |
| Rust runner: load and five WRF-Chem-rule steps | 0:15 |
| Rust runner from other checkouts: first build into `.build/bench/build/rust` | 17:10 |
| Rust runner from other checkouts: build again with nothing changed | 0:06 |
| Julia runner: `make julia-env` from an empty depot | 7:30 |
| Julia runner: start, load (16 minutes), first step (9 minutes) and four more steps (earlier pins) | 28:00 |
| Rust runner: one tolerance-mode step (`BENCH_TOLERANCE=1`; earlier pins) | 18:30 |

**Results.** On 2026-12-21, at that day's pins, on a Xeon Gold 6248 node that other jobs shared, `make bench BENCH_RUNNERS=rust` (two repeats of each WRF-Chem run):

| | 2026-12-21 |
| --- | --- |
| WRF-Chem as built, ms per step (4 columns) | 105.1 |
| WRF-Chem with gas chemistry off | 96.8 |
| WRF-Chem with aerosol off | 54.8 |
| WRF-Chem with vertical mixing off | 101.7 |
| Gas chemistry, ms per column and step | 2.1 |
| Aerosol | 12.6 |
| Vertical mixing with dry deposition | 0.9 |
| Total | 15.6 |
| Rust, WRF-Chem rule: load, s | 10.4 |
| Rust: first step, s | 1.33 |
| Rust: later steps, s | 0.603 (0.590 to 0.62) |
| Rust: per WRF-Chem | 39 |

The same build on two other nodes the same day gave later steps of 0.62 to 0.63 s and 0.56 to 0.61 s. The Julia runner and the tolerance-mode step were not timed at those pins: the Julia runner is slow there (see the Julia runtime above), and a tolerance step at step 200 does run but was not timed here. Their figures in the table below are the earlier pins'.

**The requests before 2026-12-21.** Until 2026-12-21 `bench.py requests` started a step from `stepdata.wrf_state`, which leaves out O(¹D) and O(³P), the two species KPP keeps to itself, so the runner started them from the case's fixed values and not from WRF-Chem's state, as the multistep driver's reset runs do. With Ros3 the gas chemistry then spent the step's start on a transient: at steps 200 to 204 the WRF-Chem-rule plan took 4,668 accepted and 1,715 rejected Rosenbrock steps instead of 1,737 and 77, and step 200 took 0.84 s on one thread (0.60 to 0.76 s with the requests of today, on other nodes). In the tolerance mode, whose gas chemistry is Rodas3, the 1e-2 point of the curve took 161 s with the earlier requests and 154 s with today's, on one node, so the curve was 4% high there and its shape is unchanged. The requests now take WRF-Chem's start values as `msrun.py` does (`msrun.wrf_start`). The table below, the curve of 2026-12-17 and the counts of 2026-12-19 were made with the earlier requests; the table and the counts with Rodas3, which the transient costs less (see "The gas-chemistry method").

Earlier results, on 2026-12-17, with the example's pins of then (EarthSciIntegrator d3118ca7, EarthSciAST 2c67560b, Rodas3 for the gas chemistry, the earlier requests), on Xeon Gold 6248 nodes that other jobs shared:

*Tolerance mode in this table: the settings before 2026-12-27, not the present ones (see "Settings of the tolerance mode").*

| | Quiet node | Busy node | Issue [#264](https://github.com/EarthSciML/EarthSciIntegrator/issues/264) |
| --- | --- | --- | --- |
| WRF-Chem as built, ms per step (4 columns) | 109.4 | 114.0 | 109.2 |
| WRF-Chem with gas chemistry off | 99.2 | 102.3 | 100.1 |
| WRF-Chem with aerosol off | 56.1 | 57.9 | 56.9 |
| WRF-Chem with vertical mixing off | 104.2 | 111.8 | 106.0 |
| Gas chemistry, ms per column and step | 2.5 | 2.9 | 2.3 |
| Aerosol | 13.3 | 14.0 | 13.1 |
| Vertical mixing with dry deposition | 1.3 | 0.6 | 0.8 |
| Total | 17.2 | 17.5 | 16.2 |
| Rust, WRF-Chem rule: load, s | 14.1 | 16.5 | 12–14 |
| Rust: first step, s | 3.31 | 4.02 | 3.3 |
| Rust: later steps, s | 2.12 | 2.38 | 2.13 |
| Rust: per WRF-Chem | 123 | 136 | 130 |
| Julia, WRF-Chem rule: load, s | | 967 | 1,190 |
| Julia: first step, s | | 516 | 729 |
| Julia: later steps, s | | 28.5 | 18.2 |
| Rust, tolerance mode: step 200, s | | 1,092 | 1,016 |

The quiet-node column is one repeat of each WRF-Chem run; the busy-node column for WRF-Chem and Rust is one `make bench BENCH_RUNNERS=rust` (two repeats), the Julia row comes from another busy node, and the tolerance step was run with EarthSciIntegrator, EarthSciAST and EarthSciASTDiff at their `main` of that day (`INTEGRATOR_DIR` and the others), whose WRF-Chem-rule end states are those of the example's pins to the last bit (`bench.py compare`). On a busy node the runs slow down by 5–15%, unevenly, so the small differences between WRF-Chem runs are not reliable there (vertical mixing came out at 0.2 ms per column in one such run). The Julia runner's later steps take longer than in #264 because #264 ran newer checkouts of EarthSciIntegrator and EarthSciAST than the example's Julia pins (EarthSciIntegrator with the groups of a grouped subcycle on the Julia executor's threads, decision D238, and EarthSciAST with later work on lane programs). `make bench BENCH_RUNNERS=julia` with `JL_INTEGRATOR_DIR` and `JL_AST_DIR` at those checkouts gave a load of 1,250 s, a first step of 742 s and later steps of 18.2 s (17.5 to 19.0), as in #264.

## Cost-accuracy curve

`make curve` measures what the tolerance mode's accuracy costs: for each relative tolerance of its time integration it runs recorded steps with the Rust runner on one thread, and gives the time per step against the difference of the step's end state from a reference run at a tighter tolerance. The WRF-Chem-rule mode and WRF-Chem itself are two more points. Later changes to the runners are meant to lower the whole curve, so the target runs on other checkouts as `make bench` does, and `bench.py curve-compare` sets two curves side by side.

```sh
make curve                                         # step 200; tolerances 1e-2, 1e-3, 1e-4, 1e-5; reference at 1e-7
make curve CURVE_STEPS="200 300" CURVE_TOLERANCES="1e-2 1e-3 1e-4 1e-5 1e-6"
make curve CURVE_REFERENCE=.build/curve/out/reference CURVE_OUT=.build/curve/my-branch \
    INTEGRATOR_DIR=$HOME/src/EarthSciIntegrator AST_DIR=$HOME/src/EarthSciAST
.build/venv/bin/python bench.py curve-compare .build/curve/out/curve.json .build/curve/my-branch/curve.json
```

**What is varied.** The tolerance mode has these tolerances, all set in the case's run config (`validation/wrfchem-column/build_case.sh tolerance` makes it, see that directory's README), which the planner copies into the plan:

| Tolerance | Value | Where it is set | In the curve |
| --- | --- | --- | --- |
| ASTEM sub-steps (the aerosol's gas-particle exchange, ROS2 with step doubling, grouped by level): relative tolerance | 1e-5 | `astem_substeps.tolerance.reltol`, `set_tolerance_locate.py --reltol` | varied |
| the same: absolute tolerances | gases 1 molecule cm-3, `Aerosol.r` 1e-17 mol/mol (1e-20 in the curves below), `Aerosol.n` 1e-2 per mol | `astem_substeps.tolerance.abstol`, `set_astem_abstol.py` | held |
| the same: largest sub-step | 100 s | `astem_substeps.limits`, `wrf_to_tolerance.py` | held |
| gas chemistry (CBM-Z, KPP's Rodas3 over the column) | relative 1e-3, absolute 1 molecule cm-3, first step 0.6 s | the `gaschem` leaf's `control` | held |
| MESA, the solid-salt equilibrium (semismooth Newton; at entry, after the non-volatile stage and after every ASTEM sub-step) | residual 1e-10 | each `mesa` solve's `converged.residual`, `tolerance_schedule.py` | held |
| emissions, gas mixing and particle mixing (one Rodas3 leaf; separate single steps in the curves below) | relative as the ASTEM sub-steps, absolute as theirs | the `emissions_mixing` leaf's `control`, `set_tolerance_mixing.py` | varied with the ASTEM sub-steps |
| the non-volatile stage, section moving, nucleation | none: one step each over the 60 s | | |

The curve is about the time integration of the aerosol, which is where the tolerance mode differs from the WRF-Chem-rule mode and where its cost is, so only the ASTEM relative tolerance is varied. The absolute tolerances are floors below which a value is not resolved (they are physical magnitudes, not accuracy targets), and the measure of difference below ignores values that small, so they are held. MESA's residual of 1e-10 is far below every tolerance of the curve and is held. The gas chemistry's tolerance is WRF-Chem's own KPP setting and the same in every point and in the reference that `make curve` makes, so that curve does not contain the gas chemistry's own integration error; the second table under Results does, with a reference that tightens both. How large that is was measured once at the 1e-2 point, at the earlier pins of 2026-12-17, with the gas chemistry's relative tolerance at 1e-6 (an edited run config, planned in the same way): the end state moved by at most 1.0e-4 in the gases (root mean square 4.1e-6) and by at most 5.7e-3 in one value of nitrate (root mean square 2.8e-4; the other aerosol groups by less than 3e-6), and the step took 447 s against 400 s. In the gases that is more than the curve's difference at 1e-3 and tighter; in the aerosol it is about the curve's difference at 1e-3. A curve of the fully converged column would have to tighten both.

**How a tolerance is changed.** `make curve-plans` copies the tolerance case to `.build/curve/case`, writes one run config per tolerance, `t_curve_<tolerance>.run.json`, with `set_tolerance_locate.py t_newton.run.json t_curve_<tolerance>.run.json --reltol <tolerance> --locate` and then `set_tolerance_mixing.py` (the commands with which `build_case.sh` makes the example's `t_m75_5.run.json`), and plans each into `.build/curve/plan-<tolerance>`. Nothing is edited by hand. `t_curve_1e-5.run.json` is byte for byte the example's `t_m75_5.run.json`, and its plan has the same derived documents and plan report as the example's; the plans of the other tolerances differ from it only in `reltol` and in the run config's name and hash recorded in `plan.json`. A plan takes about a minute (`.build/curve/plan-<tolerance>.log`), and the six plans of the results below took 2:14 with `make -j4 curve-plans`, at 1.6 GB.

**The reference.** The tolerance mode at `CURVE_REFERENCE_RELTOL` (1e-7), run into `CURVE_OUT/reference`. `CURVE_REFERENCE=<directory>` uses the end states of an earlier reference run instead (its `out_<step>.json` for every step of `CURVE_STEPS`), so that a rerun does not repeat it; to compare two curves, give both the same reference. A second-order method's work should go with the cube root of the tolerance, about 5 times the 1e-5 step's time from 1e-5 to 1e-7. It took 1.6 times as long (717 s), since the cost of a step grows far more slowly with the tolerance than that (below). Between 1e-6 and 1e-7 the end state still moves by 4.9e-5 at most (root mean square 1.8e-6). The differences fall about 4.5 times for each tenfold tightening, so the reference's own error is about a fifth of that, some 20 times below the difference of the 1e-5 point.

**The measure of difference.** For each value of the end state, |x − x_ref| / max(|x_ref|, floor), where the floor is the larger of 1e-3 of the largest |x_ref| of its variable (as for compare.py's relative errors against WRF-Chem) and the integration's absolute tolerance for that kind of value (1 molecule cm-3 for a gas, 1e-20 mol/mol for an aerosol component and for the water, 1e-2 per mol for number), so that neither values near zero nor variables that are near zero everywhere dominate. The values are those of the chemistry state WRF-Chem carries from step to step, in its units: the gases (without O1D and O3P, which only KPP holds, and the case's stored diagnostics), each aerosol component over the levels and sections, the number, and the aerosol water. Over a group of values, and over all of them, the table gives the largest and the root mean square, over every step of `CURVE_STEPS`. Groups: the gases; each of the ten aerosol components (sulfate, nitrate, chloride, carbonate, ammonium, sodium, calcium, other inorganic, organic carbon, black carbon), each one variable over the 59 levels and 8 sections; number; water.

**The points.** Each tolerance is served by `bench.py serve` (as `make bench` serves its runners) from WRF-Chem's state at the start of each step (the reset run's requests), and a point's time is the runner's own run time of the step. A point whose steps take less than `CURVE_REWARM` seconds (300) is served twice in one process and timed the second time, since the first includes what the runner sets up on first use (1.1 s in the WRF-Chem-rule mode); its two passes' end states are compared and recorded (they were the same bits at every point served twice below). The WRF-Chem-rule point is the example's WRF-Chem-rule plan and requests. WRF-Chem's point is its chemistry state at the end of the same step (at the exit of `chem_driver`, the last process's dump, which the compact forcing keeps), and its cost its time per column and step for the processes the column computes, from `make bench` (`CURVE_WRF`, by default `make bench`'s own `wrf` directory; `BENCH_WRF=<directory>` names another).

**Counts.** Every point runs with `ESI_PROFILE=1`, and the table gives the runtime's counts per step: the evaluations of the plan's documents by kind (Jacobian, right-hand side, held, residual, switching, and so on). The run also sets `ESI_PROFILE_JSON=<point>/profile.json`, where the runner writes the run profile of EarthSciIntegrator's `spec/profile.md`; its counts of sub-steps, rejected trials, trials, leaf steps and Jacobians, solve iterations and Jacobians, and factorizations go into the table too.

**Running the points as separate jobs.** A point (`make curve-tol-<tolerance>`, `curve-rule`, `curve-reference`) keeps its output in `CURVE_OUT/<point>` and is not run again while its `result.json` is of the same runner, plan and requests, so the points can run at the same time as separate one-thread jobs after `make curve-plans`, and `make curve` then only writes the table. `make -j<n> curve` runs them side by side in one job.

**Cost.** On Xeon Gold 6248 nodes at step 200, the default curve is about 45 minutes of one core: 6, 7, 10 and 8 minutes for the four tolerances (the three loosest are served twice), 20 seconds for the WRF-Chem-rule point and 12 minutes for the reference, plus about 5 minutes of planning (five plans, one after another); with `CURVE_REFERENCE` given, about 30 minutes. Each further step adds as much again. A point takes 2.3–2.7 GB of memory.

**Output.** The table goes to the terminal and to `CURVE_OUT/curve.txt`, everything behind it to `CURVE_OUT/curve.json`, and the figure to `CURVE_OUT/curve.png`.

**Results, before the gas chemistry was per level.** Step 200 on 2026-12-21, the Rust runner at the example's pins, the gas chemistry with one sequence of steps for the column, one thread of one Xeon Gold 6248 node that other jobs shared, each point a job of its own, all seven run at the same time on that node (so times vary by up to 10–15% between points). WRF-Chem's time per column and step is from `make bench` on the same day.

*Tolerance mode in this table: the settings before 2026-12-27, not the present ones (see "Settings of the tolerance mode").*

| Point | Time per step, s | Largest difference | Root mean square | Largest at | Gases (root mean square) | Nitrate | Chloride | Ammonium | Water | Jacobian evaluations per step |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| tolerance 1e-2 | 164 | 1.8e-2 | 8.1e-4 | nitrate, level 43, section 6 | 2.1e-6 | 3.6e-3 | 2.4e-4 | 2.0e-4 | 2.1e-4 | 14,986 |
| tolerance 1e-3 | 199 | 6.7e-3 | 2.6e-4 | nitrate, level 38, section 6 | 5.6e-7 | 1.1e-3 | 6.7e-5 | 6.0e-5 | 6.1e-5 | 18,368 |
| tolerance 1e-4 | 281 | 1.3e-3 | 5.7e-5 | nitrate, level 39, section 6 | 1.2e-7 | 2.5e-4 | 2.1e-5 | 1.6e-5 | 1.5e-5 | 27,009 |
| tolerance 1e-5 | 435 | 2.3e-4 | 1.1e-5 | nitrate, level 38, section 6 | 2.5e-8 | 4.8e-5 | 4.7e-6 | 3.5e-6 | 3.2e-6 | 43,207 |
| tolerance 1e-6 | 585 | 4.9e-5 | 1.8e-6 | nitrate, level 12, section 2 | 1.5e-8 | 8.1e-6 | 9.9e-7 | 7.4e-7 | 6.7e-7 | 61,231 |
| WRF-Chem rule | 0.76 | 2.0e2 | 2.4e0 | water, level 50, section 4 | 7.1e-4 | 4.5e0 | 2.8e-1 | 1.5e-1 | 1.0e1 | 476 |
| WRF-Chem | 0.016 | 2.0e2 | 2.4e0 | water, level 50, section 4 | 7.1e-4 | 4.5e0 | 2.8e-1 | 1.5e-1 | 1.0e1 | – |
| reference, tolerance 1e-7 | 717 | | | | | | | | | 79,729 |

The Jacobian evaluations are those of the plan's `jacobian` and `split_jacobian` documents. The other groups (sulfate, the inert components, number) differ by 1e-8 to 4e-6 (root mean square) at the tolerance points and by 1e-4 to 2e-4 at the WRF-Chem-rule point and WRF-Chem; `CURVE_OUT/curve.txt` has every group. The tolerance points at 1e-2, 1e-3 and 1e-4 and the WRF-Chem-rule point are timed on their second pass; the 1e-5 and 1e-6 points (longer than `CURVE_REWARM`) on a single pass, so they include about a second of first use.

Against the curve of 2026-12-17 (EarthSciIntegrator f56b3c2b, EarthSciAST ca579c4c, EarthSciASTDiff 371f13f, the model before [EqWeFiC #106](https://github.com/EarthSciML/EqWeFiC/pull/106) and [#107](https://github.com/EarthSciML/EqWeFiC/pull/107)), the whole curve moved down by a factor of 2.4 to 2.8 (400, 529, 789, 1,057 and 1,426 s then; the reference 1,944 s), while the differences are the same to the printed digits but for two (nitrate's largest at 1e-2 now at level 43 rather than 42, and the root mean square at 1e-3 2.6e-4 rather than 2.5e-4). The WRF-Chem-rule point took 2.05 s then; its differences from the reference are unchanged. The two curves were not made on the same node, nor at the same model, so the factor mixes the runtime's gains with those of the model changes.

*The settings before 2026-12-27, not the present ones.*

![Cost against difference at step 200](viz/cost-accuracy.png)

**With the gas chemistry per level.** Steps 200 to 204 on 2026-12-24, EarthSciIntegrator main 3798e77d with EarthSciAST 189dd8fa, one thread for each point, all points at the same time on one Xeon Gold 6248 node. The differences are over the five steps, against a reference with the gas chemistry at relative tolerance 1e-8 and the aerosol at 1e-7, so they contain the gas chemistry's own error. "Column" is the earlier configuration, "level" the present one. The instructions are user-mode instructions of the whole runner, its load included, divided by five; they are the measure to compare by, since the times of points that share a node vary by a few percent.

*Tolerance mode in this table: the settings before 2026-12-27, not the present ones (see "Settings of the tolerance mode").*

| Aerosol tolerance | Gas chemistry | Largest difference | Root mean square | Gases, largest | Gases, root mean square | Instructions per step, 10⁹ | Time per step, s |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1e-2 | column, 1e-3 | 2.7e-2 | 7.6e-4 | 1.1e-4 | 4.8e-6 | 571 | 143 |
| 1e-2 | level, 1e-3 | 2.7e-2 | 7.6e-4 | 7.3e-5 | 3.0e-6 | 577 | 145 |
| 1e-3 | column, 1e-3 | 6.8e-3 | 2.3e-4 | 1.1e-4 | 4.5e-6 | 685 | 179 |
| 1e-3 | level, 1e-3 | 6.8e-3 | 2.3e-4 | 7.3e-5 | 2.5e-6 | 681 | 178 |
| 1e-4 | column, 1e-3 | 1.3e-3 | 5.0e-5 | 1.1e-4 | 4.5e-6 | 974 | 256 |
| 1e-4 | level, 1e-3 | 1.3e-3 | 5.0e-5 | 7.3e-5 | 2.4e-6 | 986 | 258 |
| 1e-5 | column, 1e-3 | 2.3e-4 | 9.7e-6 | 1.1e-4 | 4.5e-6 | 1,466 | 380 |
| **1e-5** | **level, 1e-3** (the default) | 2.3e-4 | 9.4e-6 | 7.3e-5 | 2.4e-6 | 1,469 | 380 |
| 1e-5 | level, 1e-4 | 2.3e-4 | 9.3e-6 | 3.7e-5 | 9.0e-7 | 1,474 | 382 |
| 1e-5 | level, 1e-5 | 2.3e-4 | 9.3e-6 | 4.3e-6 | 2.0e-7 | 1,476 | 380 |
| reference, 1e-7 | level, 1e-8 | | | | | 2,655 | 630 |

Grouping by level changes the instructions of a step by -0.6% to +1.2%. At every tolerance the largest difference is a nitrate value. Tightening the gas chemistry to 1e-5 costs 0.5% more instructions and lowers the gases' error seventeenfold at most and twelvefold in the root mean square. The default stays at WRF-Chem's 1e-3.

What the curve of 2026-12-21 shows:

- **Cost grows slowly with the tolerance; the difference falls fast.** From 1e-2 to 1e-6 the time per step grows 3.6 times (about 1.4 times per tenfold tightening, so cost goes roughly as the tolerance to the power −0.14), and the evaluations of the Jacobians 4.1 times. The difference falls about 4.5 times per tenfold tightening (root mean square from 8.1e-4 to 1.8e-6, the largest from 1.8e-2 to 4.9e-5). The step doubling's error control is therefore not what sets most of the cost: even at 1e-2 a step takes 164 s and 15,000 Jacobian evaluations. The run profile counts 3,032 ASTEM sub-steps over the 59 levels at 1e-2, 1,979 trials and only 5 rejected trials; what makes so many sub-steps at a loose tolerance is a question for the tolerance-mode units.
- **Nitrate carries the difference** at every tolerance (the largest value is always a nitrate value, in section 6 at levels 38–43, and nitrate's root mean square is 10 to 15 times the next group's), followed by chloride, ammonium and the aerosol water, the semi-volatile species that move between gas and particle. The gases, sulfate, the inert components and number differ about 1,000 to 2,000 times less than nitrate.
- **The WRF-Chem-rule mode is not on the curve.** It is 200 times cheaper than the 1e-2 point and 3,000 times further from the reference (root mean square 2.4, largest 200), and WRF-Chem itself is at the same distance (its groups agree with the WRF-Chem-rule mode's to two figures), as it should be, since that mode reproduces WRF-Chem's step. Its difference is not one of tolerance but of method: WRF-Chem's one ASTEM sub-step per level and step with its phase bookkeeping, against the converged exchange. Nitrate (root mean square 4.5, largest 41), the aerosol water (10, 200) and chloride (0.28, 3.0) carry it. The largest value is the water of section 4 at level 50, which the WRF-Chem-rule mode, carrying WRF-Chem's stored water across steps, keeps on the upper (wet) branch of the deliquescence hysteresis, while the tolerance mode finds it dry. See Tolerance under Results for the same difference over the whole run.

## Counts of work

`make count` counts, on one thread, how many units of work each process does per column and step in WRF-Chem and in this column, and sets them beside each process's time, so that the factor between the two is split into a count ratio and a cost per unit. It needs what `make bench` needs, and builds WRF-Chem a second time.

```sh
make count                                    # steps 200 to 204 (COUNT_STEPS)
make count COUNT_PERF=1 BENCH_WRF=.build/bench/out/wrf   # with WRF-Chem's times and a sampling profile of it
make count INTEGRATOR_DIR=$HOME/src/EarthSciIntegrator AST_DIR=$HOME/src/EarthSciAST COUNT_PLAN=<plan of that checkout>
```

**WRF-Chem's counts.** `wrf/count.patch` adds counters to a second checkout of the same WRF pin, `.build/src/WRF-count`, which is built with the same recipe as the reference build; the patch is applied to that tree only. A counter is a named integer per domain and step (`chem/module_esm_count.F`), and some are also kept per aerosol section. The patch counts: each KPP integration's statistics (`ISTATUS`: steps, accepted and rejected steps, function and Jacobian evaluations, factorizations, solves; in the KPP template `WRF_conform/rosenbrock.f90`, so the generated integrator carries it); in MOSAIC the boxes (`mosaic`), the equilibrium constants, MTEM's `log_gamZ`, the phase-state passes and their Kelvin iterations, each call of `mesa` by outcome (all solid, all liquid, mixed), the calls and iterations of the MESA solver `mesa_ptc`, the activity coefficients (`compute_activities`), the water content (ZSR `aerosol_water`, its upper-leg form and `bin_molality`), `form_electrolytes`, ASTEM's calls, sub-steps and time-step limits, the flux of each section at each sub-step by its phase state, and the phase updates after a sub-step; and the levels of nucleation, coagulation and section moving, the column solves of vertical mixing (one per species and column) and the calls of the dry-deposition driver. With `ESM_COUNT=<file>` set, `chem_driver` appends one line of JSON per step with the domain's counts and sets them to zero; with it unset nothing is written. The counters change no result: `make count` checks that the counting build's history has the same bits as the reference run's in every variable and frame (`count.py same`).

**Ours.** The Rust runner replays `COUNT_STEPS` of the reset run in the WRF-Chem-rule mode with `ESI_PROFILE=1`, through `bench.py serve` as in `make bench`, and `count.py profile` reads the report: the time of each schedule node, the steps of each leaf, the iterations and section-iterations of each solve, the sub-steps of the grouped sub-cycles, and the evaluations of each document. These counts per node came with EarthSciIntegrator PR #296, which the example's pin has; with an older runner the table stops with a message, and `INTEGRATOR_DIR`, `AST_DIR`, `ASTDIFF_DIR` and `COUNT_PLAN` give a newer one and its plan.

**The table.** `count.py table` writes `COUNT_OUT/count.md` (`.build/count` by default): for each process, WRF-Chem's count of a unit of work and ours, WRF-Chem's time per unit and ours, their ratios, and the product, which is the ratio of the process's times. The units are a Rosenbrock step of one level (gas chemistry), an iteration of the MESA solver on one section (the equilibrium: phase state and MESA together), an ASTEM sub-step of one level (mass transfer), a level (coagulation, nucleation, section moving) and a column (vertical mixing with dry deposition). WRF-Chem's times are the switch-off differences of `make bench` over the same steps (`BENCH_WRF`, or `BENCH_OUT/wrf` when it has a `wrf.json`); the aerosol's time is split among its processes by the self time of WRF-Chem's routines in a sampling profile of the plain `wrf.exe` (`COUNT_PERF=1`, which needs `perf`). Ours are the profile's times per step, without the lane programs built on first use.

**Results.** On 2026-12-21, on a Xeon Gold 6248 node that other jobs shared, at the example's pins, steps 200 to 204, per column and step. WRF-Chem's times are those of the `make bench` run of the same job.

| Process | Unit of work | WRF-Chem count | Our count | Count ratio | WRF-Chem µs per unit | Our µs per unit | Cost ratio | Time ratio |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Gas chemistry | Rosenbrock step of one level | 361.8 | 347.4 | 0.96 | 5.4 | 413 | 77 | 74 |
| Equilibrium (phase state, MESA) | MESA solver iteration of one section | 6,754 | 7,725 | 1.14 | 1.21 | 62 | 51 | 58 |
| Mass transfer (ASTEM) | ASTEM sub-step of one level | 59 | 59 | 1.00 | 68 | 2,542 | 37 | 37 |
| Coagulation, nucleation, section moving | level | 59 | 59 | 1.00 | 10.1 | 309 | 31 | 31 |
| Vertical mixing with dry deposition | column | 1 | 1 | 1 | 600 | 9,200 | 15 | 15 |
| Total of these | | | | | | | | 52 (15.4 ms against 797 ms) |

The two columns do about the same number of units of work in every process; the factor is the cost per unit. Our gas chemistry is Ros3 started from WRF-Chem's oxygen atoms (see "The gas-chemistry method" above), and its count is WRF-Chem's accepted steps' (347.4 against 346.6). The total, 0.80 s, is the profile's sum of these processes on one thread, against a later step of 0.60 s in `make bench`: the profile's timers add their own cost. Against the counts of 2026-12-19 (EarthSciIntegrator b83dce5f, EarthSciAST 2441d2414, the model before [EqWeFiC #106](https://github.com/EarthSciML/EqWeFiC/pull/106) and [#107](https://github.com/EarthSciML/EqWeFiC/pull/107), and Rodas3 for the gas chemistry), the counts of every row but the gas chemistry are the same, and the cost per unit fell in every row: from 126 to 62 µs per MESA iteration, from 4,593 to 2,542 µs per ASTEM sub-step, from 485 to 309 µs per level of coagulation, nucleation and section moving, and from 61.8 to 9.2 ms for the vertical mixing; the time ratio of the total fell from 88 to 52. At steps 30, 100, 300 and 400, at the pins of 2026-12-19, the picture was the same (equilibrium count ratio 1.05 to 1.14; ASTEM sub-steps equal, 75 to 77 per column at steps 300 and 400), and WRF-Chem's KPP took 467 to 597 steps per column at steps 300 to 400. The vertical mixing's WRF-Chem time is a difference of about 3 ms between runs of about 110 ms and moves between 0.45 and 1.3 ms per column from one range of steps to another.

**Cost.** The counting build took 91 minutes on 4 cores; a counting run of `wrf.exe`, a profiled run and the five replayed steps took 3 minutes in the run above.
