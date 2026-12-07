# Serial 2 km thunderstorm

Run the two-hour WSM6 quarter-circle shear supercell with the EqWeFiC split-explicit coupling. The grid has 40 × 40 horizontal mass cells and 40 layers, with open lateral boundaries and a 20 km lid. Both models take 600 steps of 12 seconds and write history every five minutes. The three Runge–Kutta stages take one, three and six acoustic substeps.

## Build and run

On Linux, install Git, GNU Make, GCC and GFortran, CMake 3.20 or later, m4, Flex, Bison, the netCDF C and Fortran development libraries, Python 3.12 with venv, and Rustup. The WRF build also uses Perl and tcsh. For example, on Ubuntu 24.04 the system dependencies are available with the following command.

```sh
sudo apt-get install build-essential git cmake gfortran m4 flex bison tcsh perl \
    libnetcdf-dev libnetcdff-dev libhdf5-dev libtirpc-dev python3.12-venv
```

Clone EqWeFiC and enter the example directory. For an existing checkout, start in its `examples/thunderstorm` directory. The first build needs internet access. Allow about 16 GiB of RAM for planning and running this case.

```sh
git clone https://github.com/EarthSciML/EqWeFiC.git
cd EqWeFiC/examples/thunderstorm
rustup toolchain install 1.100.1 --profile minimal
make run
```

`make run` fetches the pinned sources, builds the release `esm` CLI and WRF, initializes the storm, plans the coupling, and integrates it. The Makefile pins EarthSciAST, EarthSciASTDiff and EarthSciIntegrator to commits from their main branches and enables Zarr output. EarthSciDiscretizations uses the revision from the original storm sweep. WRF uses v4.8.0 with double-precision arithmetic and MPI and OpenMP disabled. `JOBS=4 make run` allows four **build** jobs. Both forecast runs use one numerical worker.

WRF's `ideal` executable reads the upstream `em_quarter_ss/input_sounding` and this example's `namelist.input`, then writes `.build/wrf-run/wrfinput_d01`. The example reads that file to initialize the EqWeFiC coupling, including the staggered winds, column mass and all six water species. The model equations and split schedule come from the checked-out EqWeFiC coupling.

## Outputs and comparison

| Command | Result |
| --- | --- |
| `make build` | Builds `.build/target/release/esm` |
| `make inputs` | Creates the WRF initial file and the runnable EqWeFiC case in `.build/case` |
| `make plan` | Validates the model and saves the plan in `.build/plan` |
| `make run` | Writes 25 snapshots to `.build/out.zarr` |
| `make reference` | Runs serial WRF from the same initial file and writes its history in `.build/wrf-run` |
| `make compare` | Creates `.build/esm.nc` and `.build/wrf.nc` on the same staggered grid and prints field errors at common times |
| `make clean` | Removes this example's `.build`, including its source checkouts, binaries, plan, logs and results |

With the pinned WRF reference and five-minute output, the peak updraft is 53.46 m/s at 85 minutes and the peak graupel mixing ratio is 15.93 g/kg at 55 minutes.

The comparison reports the maximum absolute difference divided by the reference field's maximum absolute value at each output time. For moist potential temperature it uses the perturbation relative to 300 K. A dash marks two identically zero fields.

For timing, prepare the executables, inputs and plan first. Then time each run separately on an idle machine. To repeat a run, remove its completion marker. The next run replaces that model's output.

```sh
make plan
rm -f .build/run.done
time make run
rm -f .build/wrf.done
time make reference
make compare
```

The CLI prints plan loading and integration times separately. The shell timings include process startup and output. `make clean` leaves the shared Rustup, Cargo and pip caches available for other projects.

## XLA compiler

`make run-xla` runs the same plan with every operator's right-hand side compiled by XLA (`esm run --compiler xla`) instead of EarthSciAST's native tape. It uses a second CLI built in `.build/target-xla` from branches that are not yet on main: `xla-storm-perf` of the ctessum-claude forks of EarthSciAST and EarthSciIntegrator, pinned in the Makefile. The build downloads the prebuilt XLA CPU library (xla_extension 0.10.0, checksum-verified by EarthSciAST's `scripts/fetch-xla-extension.sh`) and generates its bindings with bindgen, so it also needs curl and libclang. On Ubuntu, install them with `sudo apt-get install curl libclang-dev`. If bindgen cannot find `stdbool.h`, export `BINDGEN_EXTRA_CLANG_ARGS="-I$(gcc -print-file-name=include)"`.

| Command | Result |
| --- | --- |
| `make build-xla` | Builds `.build/target-xla/release/esm` |
| `make plan-xla` | Saves the XLA build's plan in `.build/plan-xla` |
| `make run-xla` | Writes 25 snapshots to `.build/out-xla.zarr` |
| `make compare-xla` | Creates `.build/esm-xla.nc` and compares it with `.build/wrf.nc` |

The tape run and the XLA run share the plan's output store, so `make` runs them one at a time. The Makefile sets `XLA_FLAGS=--xla_cpu_multi_thread_eigen=false`, which keeps XLA on one thread like the other runs.

Single-threaded timings, one pinned core each, measured 2026-12-07 on an Intel Xeon Gold 6248 node at load average 5-9:

| Run | Load (s) | Integration (s) | Per step (ms) |
| --- | --- | --- | --- |
| WRF v4.8.0 (`wrf.exe`, whole run, CPU time) | – | 91 | 152 |
| EarthSciML, native tape | 15 | 1560 | 2600 |
| EarthSciML, XLA | 47 | 1220 | 2033 |

The XLA run integrates about 22 % faster than the native tape but is still about 13 times slower than WRF. Its final-state statistics agree with the native run's to five significant figures. Against WRF, its field errors are below 1e-5 for the first hour and grow chaotically to between 1e-3 and 3e-2 at two hours. Of the XLA run's 1220 s, 950 s are spent in document evaluations, and 648 s of those are inside XLA. The largest documents are WSM6 sedimentation at 380 ms per step and the acoustic substeps at about 0.7 s per step. The sedimentation step evaluates every layer pair in each column, so it costs O(N²) in the 40 layers where WRF's loop costs O(N).

## Animation

`viz/animate.jl` renders a slide animation of the two runs, showing the EarthSciML storm in 3-D, both runs' composite reflectivity, their difference, and how far apart the runs drift over time. `viz/README.md` explains how to run it and how to read it.
