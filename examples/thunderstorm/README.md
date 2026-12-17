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

## XLA compiler

`make run-xla` runs the same case with every operator's right-hand side compiled by XLA (`esm run --compiler xla`) instead of EarthSciAST's native tape. It uses a second CLI built in `.build/target-xla` from branches of the ctessum-claude forks that are not yet on main, pinned in the Makefile:

- **EarthSciAST:** the XLA right-hand side, `esm run --compiler` and the XLA performance work.
- **EarthSciIntegrator:** the compiler choice at load time, whole-block copies between the state layouts, and WRF's linearized vertically implicit acoustic step.
- **EarthSciDiscretizations:** WSM6 sedimentation as an O(N) scan.

The XLA plan uses its own EarthSciDiscretizations checkout and run config. The config, `couplings/eqweather_wsm6_tke_ideal_split_open.xla.run.json` in the case, adds `implicit_solve: "linearized"` to the acoustic step. That step does one linear solve per substep, as WRF's `advance_w` does, where the tape run iterates Newton to convergence.

The build downloads the prebuilt XLA CPU library (xla_extension 0.10.0, checksum-verified by EarthSciAST's `scripts/fetch-xla-extension.sh`) and generates its bindings with bindgen, so it also needs curl and libclang. On Ubuntu, install them with `sudo apt-get install curl libclang-dev`. If bindgen cannot find `stdbool.h`, export `BINDGEN_EXTRA_CLANG_ARGS="-I$(gcc -print-file-name=include)"`.

| Command | Result |
| --- | --- |
| `make build-xla` | Builds `.build/target-xla/release/esm` |
| `make plan-xla` | Saves the XLA build's plan in `.build/plan-xla` |
| `make run-xla` | Writes the forecast snapshots to `.build/out-xla.zarr` |
| `make compare-xla` | Creates `.build/esm-xla.nc` and compares it with `.build/wrf.nc` |

The tape run and the XLA run share the plan's output store, so `make` runs them one at a time. The Makefile sets `XLA_FLAGS=--xla_cpu_multi_thread_eigen=false`, which keeps XLA on one thread like the other runs.

### Earlier 2 km benchmark

The timings and accuracy figures below come from the earlier 2 km WSM6 case without TKE. Runs used one pinned core each on an Intel Xeon Gold 6248 node on 2026-12-07. The first two EarthSciML rows ran at load average 5–9 and the last two at 6–8.

| Run | Load (s) | Integration (s) | Per step (ms) |
| --- | --- | --- | --- |
| WRF v4.8.0 (`wrf.exe`, whole run, CPU time) | – | 91 | 152 |
| EarthSciML, native tape (main pins, Newton acoustic step) | 15 | 1560 | 2600 |
| EarthSciML, XLA, first version | 47 | 1220 | 2033 |
| EarthSciML, XLA build, native tape | 13 | 848 | 1413 |
| EarthSciML, XLA build, XLA | 42 | 715 | 1192 |

The last two rows use the XLA build's pins and its linearized acoustic step, once with the native tape (`esm run --compiler native`) and once with XLA. Those pins brought three changes:

- **Sedimentation:** WSM6 sedimentation now evaluates each column as a scan instead of over every layer pair. It went from 380 to 74 ms per step.
- **Acoustic step:** the linearized step makes one right-hand-side call per substep instead of three.
- **Host copies:** the integrator copies whole blocks between its state layouts instead of single elements.

The XLA run is still about 8 times slower than WRF. Of its 715 s, 503 s are spent in document evaluations, and 388 s of those are inside XLA. The largest documents per step are:

| Document | ms per step |
| --- | --- |
| Slow dynamics tendencies (`dyn_slow`, three stages) | 134 |
| Vertical acoustic step (right-hand side, Jacobian and held values) | 226 |
| Horizontal acoustic step | 145 |
| WSM6 microphysics (`mp_call`) | 106 |
| Moist scalars | 108 |
| WSM6 sedimentation (`mp_fallout`) | 74 |

The remaining 212 s are the integrator's own work outside the documents: linear algebra and layout copies.

**Accuracy:** against WRF, the field errors in the first hour are below 4e-5 for the dynamics fields and below 4e-4 for the hydrometeors. At two hours they have grown chaotically to between 1e-3 and 3e-2, the same as the first XLA version's. The XLA and native-tape runs of the XLA build agree to 1e-5 at one hour and 2e-3 at two.

## Julia planner and runtime

`make run-julia` plans the same run config with EarthSciIntegrator.jl's planner and runs it with its runtime. The runtime builds each derived document with EarthSciAST.jl's native compiler. It uses Julia 1.13 (`JULIA=/path/to/julia` to choose one) and three sources pinned in the Makefile from branches of the ctessum-claude forks that are not yet on main:

- **EarthSciIntegrator:** the Julia planner writes the acoustic step's `split_jacobian` document. The runtime stores the implicit acoustic stage's Jacobian as independent column blocks, not as a dense matrix. A document's slot map and layout are kept per variable, not per element, and an operator's switching documents are built only when an adaptive leaf asks for them.
- **EarthSciAST:** type-stable cell loops in the program build.
- **EarthSciASTDiff:** a main commit.

The registered packages are those of `julia/Manifest.toml`, in a depot under `.build`. The plan uses the XLA build's EarthSciDiscretizations checkout.

| Command | Result |
| --- | --- |
| `make julia-env` | Fetches the sources and precompiles the environment (about 30 minutes the first time on an AMD EPYC 7713; the plan and the run then load the cache) |
| `make plan-julia` | Saves the Julia planner's plan in `.build/plan-julia` |
| `make run-julia` | Writes the forecast snapshots to `.build/out-julia.zarr` |
| `make compare-julia` | Creates `.build/esm-julia.nc` and compares it with `.build/wrf.nc` and with the Rust run's `.build/esm.nc` |
| `make julia-clean` | Removes the Julia sources, environment, depot, plan and run |

The tape, XLA and Julia runs share the plan's output store, so `make` runs them one at a time.

**Status: the Julia run does not yet complete.** The plan and the build work, but the first step runs out of memory. These figures are from 2026-12-17, with five 4 s steps, one thread and an AMD EPYC 7713 node at load average about 100 of 128 cores:

| Step | Wall time | Peak RSS |
| --- | ---: | ---: |
| `make plan-julia` | 72 min (28 min with the main-branch EarthSciDiscretizations pin) | 10.1 GB |
| Building the run from the plan (22 derived documents) | 23 min | 57.4 GB |
| First step | killed: out of memory at 200 GB after about 1 h 50 min | > 200 GB |

The first evaluation of the WSM6 sedimentation map (`mp_fallout.map.esm`) compiles its generated code. That compile did not finish:

- **In the run:** it took the run's memory from 57 GB to the 200 GB limit in about 1 h 50 min, still inside Julia's lowering of a generated function.
- **Standalone:** it ran for more than 40 minutes with that document alone.

Its four tendency equations, `Sed.dq*_dt`, have about 73,000 expression nodes each, nest 52 deep and contain 745 `faq`s. With the main-branch EarthSciDiscretizations pin the document is the O(N²) form, and building it took longer than 30 minutes and more than 80 GB before its first evaluation. Until EarthSciAST.jl's native compiler handles this document, `make run-julia` stops there and writes no accuracy figures. The Rust run takes 9 min 23 s and 15.4 GB to plan and 151 s to load the plan; see [Cost](#cost).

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
