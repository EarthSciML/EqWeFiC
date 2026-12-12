# Serial 800 m thunderstorm

Run the two-hour WSM6 quarter-circle shear supercell with the EqWeFiC split-explicit coupling and the 1.5-order TKE closure (`diff_opt = 2`, `km_opt = 2`). The grid has 100 × 100 horizontal mass cells of 800 m and 40 layers, with open lateral boundaries and a 20 km lid. Both models take 1800 steps of 4 seconds and write history every minute. The three Runge–Kutta stages take one, three and six acoustic substeps. The TKE starts from zero, as in WRF.

## Build and run

On Linux, install Git, GNU Make, GCC and GFortran, CMake 3.20 or later, m4, Flex, Bison, the netCDF C and Fortran development libraries, Python 3.12 with venv, and Rustup. The WRF build also uses Perl and tcsh. For example, on Ubuntu 24.04 the system dependencies are available with the following command.

```sh
sudo apt-get install build-essential git cmake gfortran m4 flex bison tcsh perl \
    libnetcdf-dev libnetcdff-dev libhdf5-dev libtirpc-dev python3.12-venv
```

Clone EqWeFiC and enter the example directory. For an existing checkout, start in its `examples/thunderstorm` directory. The first build needs internet access. Allow about 48 GiB of RAM for running this case and half a day of CPU time; see [Cost](#cost).

```sh
git clone https://github.com/EarthSciML/EqWeFiC.git
cd EqWeFiC/examples/thunderstorm
rustup toolchain install 1.100.1 --profile minimal
make run
```

`make run` fetches the pinned sources, builds the release `esm` CLI and WRF, initializes the storm, plans the coupling, and integrates it. The Makefile pins EarthSciAST, EarthSciASTDiff and EarthSciIntegrator to commits from their main branches and enables Zarr output. EarthSciDiscretizations is pinned the same way. WRF uses v4.8.0 with double-precision arithmetic and MPI and OpenMP disabled. `JOBS=4 make run` allows four **build** jobs. Both forecast runs use one numerical worker.

WRF's `ideal` executable reads the upstream `em_quarter_ss/input_sounding` and this example's `namelist.input`, then writes `.build/wrf-run/wrfinput_d01`. The example reads that file to initialize the EqWeFiC coupling, including the staggered winds, column mass and all six water species. The model equations and split schedule come from the checked-out EqWeFiC coupling.

## Outputs and comparison

| Command | Result |
| --- | --- |
| `make build` | Builds `.build/target/release/esm` |
| `make inputs` | Creates the WRF initial file and the runnable EqWeFiC case in `.build/case` |
| `make plan` | Validates the model and saves the plan in `.build/plan` |
| `make run` | Writes 121 snapshots to `.build/out.zarr` (2.4 GB) |
| `make reference` | Runs serial WRF from the same initial file and writes its history in `.build/wrf-run` |
| `make compare` | Creates `.build/esm.nc` and `.build/wrf.nc` on the same staggered grid and prints field errors at common times |
| `make clean` | Removes this example's `.build`, including its source checkouts, binaries, plan, logs and results |

With the pinned WRF reference and one-minute output, the peak updraft is 57.913 m/s at 95 minutes and the peak graupel mixing ratio is 16.349 g/kg at 75 minutes. The EqWeFiC run gives 57.913 m/s and 16.349 g/kg at the same times.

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

## Cost

Measured on 2026-12-05 and 2026-12-06 with one thread each, using the same build and the same `.build` inputs. The EqWeFiC forecast ran on an Intel Xeon Gold 6248 (2.5 GHz) and WRF on an Intel Xeon Platinum 8358 (2.6 GHz). The plan was timed on the same grid and binary with a five-minute end time instead of two hours.

| Step | Wall time | Peak RSS |
| --- | ---: | ---: |
| `make plan` (EqWeFiC) | 9 min 23 s | 15.4 GB |
| `make run` (EqWeFiC) | 11 h 50 min (151 s loading the plan, 11 h 48 min integrating) | 46.5 GB |
| `make reference` (WRF) | 34 min 35 s | 0.88 GB |

On the same Xeon Platinum 8358 as WRF, the first five simulated minutes of the EqWeFiC forecast took 19.7 s per 4 s step, which puts the whole forecast at about 10 hours, or about 17 times serial WRF. It also needs about 50 times WRF's memory. Peak memory does not grow with the length of the run: the five-minute run peaked at 46.4 GB as well. It runs the coupled equations through a general-purpose compiled right-hand side (102,601 evaluations for the 1800 steps), while WRF runs hand-written Fortran loops. This example checks that the two compute the same storm, not their speed.

## Animation

`viz/animate.jl` renders a slide animation of the two runs, showing the EarthSciML storm in 3-D, both runs' composite reflectivity, their difference, and how far apart the runs drift over time. `viz/README.md` explains how to run it and how to read it.
