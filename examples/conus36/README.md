# Serial CONUS 36 km real-data run

Run a real-data forecast over the contiguous United States with EqWeFiC's full-physics coupling (`couplings/eqweather_real_cu_conus36.esm`, stage S5) and compare it with serial WRF from the same initial and boundary files. The grid is WRF's Lambert conformal CONUS domain at 36 km: 125 × 85 mass cells, 40 layers and a 50 hPa lid, centered at 38.5 N, 97.5 W. The forecast starts at 2012-06-25 00 UTC from ERA5, with ERA5 lateral boundaries every 3 hours. Both models take steps of 180 s; the default run is 3 hours (60 steps) and `RUN_MINUTES=1440` gives the 24-hour run.

The coupling has the physics of WRF's namelist:

| | WRF option | EqWeFiC |
| --- | --- | --- |
| Dynamics | split-explicit ARW, `hybrid_opt 2`, `diff_opt 2`, `km_opt 4`, `damp_opt 3`, `w_damping 1`, `epssm 0.1` | split-explicit schedule of the same equations, Smagorinsky deformation K with its terrain-slope limiter |
| Lateral boundaries | `specified`, `spec_bdy_width 5`, `relax_zone 4` | WRF's specified and relaxation zones, from `wrfbdy_d01` |
| Microphysics | WSM6 (`mp_physics 6`) | `components/atmospheric_dynamics/wsm6` |
| Cumulus | New Tiedtke (`cu_physics 16`, `cudt 0`) | `components/atmospheric_dynamics/ntiedtke` |
| Radiation | Dudhia shortwave and RRTM longwave (`radt 30`) | `components/atmospheric_radiation` |
| Boundary layer | YSU (`bl_pbl_physics 1`, `bldt 0`) | `components/atmospheric_dynamics/ysu` |
| Surface layer | revised MM5 (`sf_sfclay_physics 1`) | `components/atmospheric_dynamics/sfclayrev` |
| Land surface | Noah, 4 soil layers (`sf_surface_physics 2`) | `components/land_surface/noah` |
| Orographic drag | GWDO (`gwd_opt 1`) | `components/atmospheric_dynamics/gwdo` |

The run configuration, `couplings/eqweather_real_cu_conus36.run.json`, schedules the physics as WRF's `solve_em` does: radiation every 30 minutes, the surface, boundary layer, orographic drag and cumulus once per step at the step's start, their tendencies held over the three Runge–Kutta stages, and the microphysics at the step's end. Its `description` explains each node.

## Build and run

On Linux, install Git, GNU Make, GCC and GFortran, CMake 3.20 or later, m4, Flex, Bison, tcsh, Perl, curl, the netCDF C and Fortran development libraries and `ncgen`, Python 3.12 with venv, and Rustup. For example, on Ubuntu 24.04 the system dependencies are available with the following command.

```sh
sudo apt-get install build-essential git cmake gfortran m4 flex bison tcsh perl curl ca-certificates \
    libnetcdf-dev libnetcdff-dev netcdf-bin libhdf5-dev libtirpc-dev python3 python3.12-venv
```

Clone EqWeFiC and enter the example directory. The first build needs internet access and downloads 31 GB of input data. Allow about 110 GB of RAM, 70 GB of disk and three and a half hours for the default 3-hour run; see [Cost](#cost).

```sh
git clone https://github.com/EarthSciML/EqWeFiC.git
cd EqWeFiC/examples/conus36
rustup toolchain install 1.100.1 --profile minimal
make run
```

`make run` fetches the pinned sources and the input data, builds the release `esm` CLI, WRF and WPS, makes WRF's initial and boundary files, prepares the EqWeFiC case, plans it and integrates it. `JOBS=16 make run` allows 16 **build** jobs. The forecasts use one numerical worker, as WRF runs serially here. `RUN_MINUTES=1440 make run` runs 24 hours instead of 3; every run length has its own case, plan and output directories, so the two can share one build. `BUILD=<dir>` puts the build directory somewhere other than `.build` (it holds about 70 GB after a 3-hour run and its reference).

### Pins

The Makefile pins EarthSciAST, EarthSciASTDiff, EarthSciIntegrator and EarthSciDiscretizations to commits on their main branches, and enables Zarr output:

- **EarthSciAST** `a0962e812`, which includes [#1053](https://github.com/EarthSciML/EarthSciAST/pull/1053) (shared subtrees when stacking a recurrence group, which cuts the planning time) and [#1058](https://github.com/EarthSciML/EarthSciAST/pull/1058) (taped right-hand sides tiled by column).
- **EarthSciASTDiff** `371f13f52`.
- **EarthSciIntegrator** `d3118ca7`, which includes the `split_explicit` schedule and [#244](https://github.com/EarthSciML/EarthSciIntegrator/pull/244) (pattern linearity through a recurrence group, which New Tiedtke's ascent needs).
- **EarthSciDiscretizations** `2ecea9e3` (#88, WSM6's fall distance as a scan), the commit the committed S5 runs used.

WRF is v4.8.0, built in double precision with MPI and OpenMP disabled, plus `wrf-consistency.patch` (see [WRF](#wrf)). WPS is v4.7.0 and `era5_to_int` is NCAR's at `751a0a2`, plus `wps/era5_to_int.patch`.

## Input data and preprocessing

The case is made with WPS from public data:

1. **Static geography.** The [WPS mandatory high-resolution geography](https://www2.mmm.ucar.edu/wrf/users/download/get_sources_wps_geog.html) (`geog_high_res_mandatory.tar.gz`, 2.8 GB, 29 GB unpacked), checksum in `wps/geog.sha256`. `geogrid` with `geog_data_res = 'default'` reads MODIS land use (21 categories with lakes), GMTED2010 30" terrain, the STATSGO/FAO soil types, the MODIS albedo, greenness, LAI and snow albedo, and the 10' orographic statistics.
2. **Orographic statistics for GWDO.** WRF 4.8's GWDO needs `ELVMAX`, which WPS's `geogrid` does not write: `real.exe` then leaves it at 0 and GWDO never acts, without a warning (FORTRAN_BUGS B17). The Makefile runs WPS's `util/compute_gwdo.py` on `geo_em.d01.nc` after `geogrid`. It recomputes `CON`, `VAR`, `OA1`–`OA4`, `OL1`–`OL4` and `ELVMAX` from the 30" terrain over a box of twice the grid spacing. The script's `SourceData.py` imports cartopy without using it, so an empty module stands in for it.
3. **Meteorology.** [ERA5](https://rda.ucar.edu/datasets/d633000/) on 0.25° pressure levels and at the surface, 31 files (28 GB) from the [NSF NCAR ERA5 bucket on AWS](https://registry.opendata.aws/nsf-ncar-era5/), which needs no account. Their checksums are in `wps/era5.sha256`. NCAR's `era5_to_int -i` writes WPS intermediate files every 3 hours from 2012-06-25 00 UTC to 06-26 00 UTC; `wps/era5_to_int.patch` reads the surface pressure and the surface geopotential from the 0.25° files, since the bucket does not carry the Gaussian-grid model-level files the script expects. `metgrid` then interpolates them with the stock `METGRID.TBL.ARW`.
4. **Initial and boundary files.** `real.exe`, with this example's `namelist.input`, writes `wrfinput_d01` and `wrfbdy_d01` (8 boundary records) in `.build/real`.
5. **WRF's initialized land surface.** A one-step `wrf.exe` run in `.build/wrf-init` writes the history at the initial time. The coupling's land surface and radiation read their initial albedo, emissivity, skin temperature, soil, snow and canopy state from it, which is WRF's state after its own physics initialization.

`prepare_case.py` points the coupling's four data mounts at these files and writes the runnable case with `tools/real_run_case.py`, the tool the committed runs used. That tool copies the documents the coupling mounts and writes the host geometry from `wrfinput_d01` into the host's parameter defaults, because EarthSciIntegrator's planner samples every data-fed parameter independently and no geometry survives that (see the tool's docstring). The initial state, the boundaries and every equation still come from the coupling.

### WRF

`wrf-consistency.patch` changes three lines of WRF v4.8.0. The reference runs the S5 work was measured against used them, and so does `make reference`:

- **N130** (`module_small_step_em.F`, `advance_w`): the acoustic w–φ step divides two terms by the column mass of the substep's end, `mu_ts`, and the rest by the stage's `mu_t`. The patch uses `mu_t` for all of them, which is what the coupling's acoustic step does.
- **B42** (`module_first_rk_step_part2.F`): the physics' θ_m tendency uses the previous step's θ_m (`t_1`, which `small_step_prep` updates only later in the step). The patch passes the current one (`t_2`).

Both change WRF's result at round-off level per step; with full physics on real data that difference grows to about 3e-3 of the field in an hour (`data/eqwefic/notes/conus_scoping.md` §9.2). Without `wrf-consistency.patch`, `make reference` is stock WRF v4.8.0.

WRF and WPS are built with CMake (`configure_new`). `wrf-cmake-msg.patch` widens a 256-character message buffer in WRF's netCDF I/O layer: the CMake build hands the preprocessor absolute source paths, which the layer's warnings quote, and from a long checkout path `real.exe` stops with a Fortran "End of record" on the first optional field it does not find. It changes no result.

## Outputs and comparison

| Command | Result |
| --- | --- |
| `make build` | Builds `.build/target/release/esm`, WRF and WPS |
| `make data` | Downloads and checks the geography and ERA5 files into `.build/data` |
| `make inputs` | Runs WPS, `real.exe` and the one-step `wrf.exe`, writing `.build/real/wrf{input,bdy}_d01` and `.build/wrf-init` |
| `make case` | Writes the runnable EqWeFiC case in `.build/case-180min` |
| `make plan` | Validates the model and saves the plan in `.build/plan-180min` |
| `make run` | Writes the forecast to `.build/out-180min`: `out_steps.zarr` every step (1.3 GB for 3 h) and `out_hourly.zarr` every hour |
| `make reference` | Runs serial WRF from the same `wrfinput_d01` and `wrfbdy_d01` and writes its history in `.build/wrf-180min` (4.5 GB for 3 h) |
| `make compare` | Writes error tables to `.build/compare-180min` |
| `make clean` | Removes the build directory, including its source checkouts, input data, binaries, plans and results |

With `RUN_MINUTES=1440`, every `180min` above becomes `1440min`, and both models write history hourly.

`make compare` runs two of EqWeFiC's tools on the run's output and WRF's history at every common time:

- `tools/compare_real_run.py`: U, V, W, PH, θ_m, MU and q_v, as max\|EqWeFiC − WRF\| / max\|WRF\| (`fields.md`), also over the change since the initial time (in the first steps that is the meaningful one) and as the domain RMS difference. It also writes the lowest-level θ_m error by land class (`thm_by_land_class.md`).
- `tools/compare_real_surface.py`: the skin temperature, albedo, emissivity, canopy water, soil temperature and moisture, the surface fluxes, friction velocity, roughness, PBL height and surface radiation, by land class (`surface.md`).

The output stores hold the coupled (mass-weighted) states, which the tools uncouple with the run's own column mass as the host does.

## Results

These are the committed S5 runs (`data/eqwefic/conus36/c2_s5cu/err_{3h,24h}_*_c.md` and `data/eqwefic/notes/conus_c2.md`, run c). They used the same coupling and run configuration as this example, the reference described under [WRF](#wrf), the binary EarthSciAST `1407a14c2` + #1053, and inputs from the same data and namelists that differ from this example's in the sixth digit (see [Verification](#verification)).

**Fields.** max\|EqWeFiC − WRF\| / max\|WRF\|:

| Time | U | V | W | θ_m | MU | q_v |
| --- | --- | --- | --- | --- | --- | --- |
| 1 step (180 s) | 3.0e-2 | 1.7e-2 | 4.6e-2 | 7.7e-3 | 3.5e-3 | 5.8e-2 |
| 30 min | 8.2e-2 | 5.6e-2 | 0.32 | 2.7e-2 | 3.6e-2 | 0.10 |
| 1 h | 7.3e-2 | 6.0e-2 | 0.30 | 2.9e-2 | 4.3e-2 | 0.12 |
| 2 h | 8.5e-2 | 6.8e-2 | 0.33 | 1.4e-2 | 5.4e-2 | 7.1e-2 |
| 3 h | 9.3e-2 | 0.10 | 0.28 | 1.1e-2 | 1.3e-2 | 7.1e-2 |

θ_m is WRF's `THM`, the perturbation from 300 K, so 1.1e-2 at 3 h is a largest difference of 2.3 K; the domain RMS difference is 0.026 K. Cloud water is 0.68 at 3 h and rain water 0.11: convective clouds sit in slightly different columns.

**Precipitation.** Domain sums over the 10,625 columns, mm:

| Time | RAINC, WRF | RAINC, EqWeFiC | RAINNC, WRF | RAINNC, EqWeFiC |
| --- | ---: | ---: | ---: | ---: |
| 1 h | 281.8 | 279.2 | 172.3 | 159.0 |
| 2 h | 568.9 | 566.3 | 634.3 | 598.0 |
| 3 h | 794.3 | 793.6 | 1167 | 1107 |

The convective rain (New Tiedtke) agrees to 0.1% at 3 h and falls in 697 columns against WRF's 703. The grid-scale rain (WSM6) is 5% lower.

**Convection.** The RMS of the EqWeFiC − WRF difference, divided by the RMS of convection's own effect (WRF's S5 reference minus WRF's reference without cumulus):

| Time | θ_m | q_v | U | V |
| --- | --- | --- | --- | --- |
| 1 step | 0.13 | 0.12 | 0.13 | 0.08 |
| 1 h | 0.28 | 0.27 | 0.29 | 0.23 |
| 2 h | 0.23 | 0.23 | 0.26 | 0.25 |
| 3 h | 0.19 | 0.21 | 0.24 | 0.23 |

So EqWeFiC reproduces about four fifths of the change convection makes in WRF's forecast.

**24 hours** (`RUN_MINUTES=1440`; the committed run c, `err_24h_*_c.md`, compared with WRF's hourly history):

| Time | U | V | W | θ_m | MU | q_v | θ_m RMS (K) | convection ratio, θ_m / U |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 6 h | 0.24 | 0.15 | 0.84 | 4.8e-2 | 5.7e-2 | 0.14 | 0.081 | 0.38 / 0.33 |
| 12 h | 9.4e-2 | 6.7e-2 | 0.47 | 1.3e-2 | 2.1e-2 | 0.14 | 0.065 | 0.16 / 0.15 |
| 18 h | 7.8e-2 | 0.14 | 0.43 | 1.7e-2 | 2.3e-2 | 0.21 | 0.088 | 0.17 / 0.14 |
| 24 h | 0.11 | 0.15 | 0.45 | 2.9e-2 | 4.2e-2 | 0.20 | 0.125 | 0.19 / 0.18 |

The convective rain's domain sum is 18,536 mm against WRF's 18,467 mm at 24 h (+0.4%), in 3025 raining columns against 3033. The ratio to convection's effect peaks at 6 hours and does not grow after that. On real data with full physics a round-off difference grows to the size of these errors within a day (§9.2 of the scoping note), so the 24-hour comparison is statistical: the stages before cumulus (S4, S5a) also reach 0.2–0.3 m/s RMS in U by 24 hours.

**Known differences:**

- **The first step's pressure (FORTRAN_BUGS N143).** WRF's first step reads the pressure that `real.exe` wrote, which differs from the equation-of-state pressure of the same state by up to 1.5e-4; from the second step WRF re-diagnoses it. The coupling uses the equation-of-state pressure from the start. That is the whole of the first step's error at 23 columns with θ errors over 0.1 K (worst 1.67 K): a diagnostic run that gave the cumulus WRF's first-step pressure made the first step near-exact, and changed nothing measurable at 1–3 hours.
- **The cumulus forcing's timing.** New Tiedtke reads the advective θ and q_v tendencies. WRF takes them from the third Runge–Kutta stage's input; the coupling takes them at the split's end, half a step later. Per step this moves the scheme's output by a median 4.7% of its window maximum, more during spin-up (`conus_c2.md`, S5 log).
- **Noah's frozen precipitation fraction** is formed from the land state, so in a column with both cumulus rain and frozen grid-scale precipitation it is lower than WRF's by the cumulus share. In this June case 2 of 179,404 precipitating land column-steps change Noah's snow branch.

## Verification

The example was run from this branch's files with an empty build directory, in an Ubuntu 24.04 container with exactly the packages listed above, on Slurm (AMD EPYC 7713 nodes), on 2026-12-16. `make build inputs` fetched every pinned source, built `esm` (0.20.1), WRF and WPS, downloaded and checked the geography and all 31 ERA5 files, and ran geogrid, `compute_gwdo.py`, `era5_to_int`, metgrid, `real.exe` and the one-step `wrf.exe`. `make case`, `make plan`, `make reference`, `make run` and `make compare` followed, for the default 3 hours and for `RUN_MINUTES=30`.

**Against the committed inputs.** The committed S5 runs were made from the same data and namelists with WPS 4.3's geogrid and metgrid in another container and WRF built with its legacy `configure -r8` (`data/eqwefic/notes/conus_scoping.md` §9.1). This example's files are not bitwise the same:

- The land use, vegetation and soil categories and every GWDO statistic (`CON`, `VAR`, `OA*`, `OL*`, `ELVMAX`) are identical.
- The state in `wrfinput_d01` differs by at most 7e-6 of the field in U, V, θ and MU, 1.4e-5 in q_v and 1.6e-6 in PH; the terrain by at most 4.6 cm in 486 of the 10,625 columns, and the boundaries by up to 2e-4. The geogrid output already differs in its map factors and latitudes at single-precision round-off (2e-7), and in the interpolated fields by up to 5e-4 at a few cells.
- `prepare_case.py` with the committed files gives a case identical to the committed run c's in every file but the paths. With this example's files, the 66,000 geometry defaults it writes into the host differ at the same 1e-5 level, and nothing else does.

WRF from these inputs (`make reference`) follows the committed reference to 4e-5 for the first half hour, then the difference grows as any round-off difference does on this case: max/max 1.4e-3 in U at 1 h, 5.5e-2 at 2 h and 9.8e-2 at 3 h, with W at 0.32 and θ_m at 6e-3. That is as large as EqWeFiC's own difference from WRF after 2 hours, so the field errors this example reproduces from its own inputs should agree with the tables above through the first hour and statistically after that. The domain rain sums agree to 0.1% at every hour (RAINC 795.2 against 794.3 mm at 3 h, RAINNC 1167.1 against 1167.3).

**This example's results.** Through the first hour, `make compare` gives the committed run's errors to every digit printed in [Results](#results): at 30 minutes U 8.22e-2, V 5.58e-2, W 0.320, θ_m 2.66e-2, MU 3.60e-2 and q_v 0.100, and at 1 hour 7.27e-2, 6.01e-2, 0.302, 2.89e-2, 4.30e-2 and 0.123. After that the two differ as their references do:

| Time | U | V | W | θ_m | MU | q_v | θ_m RMS (K) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2 h | 8.5e-2 | 5.5e-2 | 0.33 | 6.5e-3 | 1.9e-2 | 5.4e-2 | 0.027 |
| 3 h | 8.2e-2 | 0.14 | 0.33 | 7.9e-3 | 1.7e-2 | 7.1e-2 | 0.026 |

The convective rain's domain sum is 279.3, 566.4 and 793.9 mm at 1, 2 and 3 hours, against this example's WRF's 281.9, 568.0 and 795.2 mm, in 699 raining columns against 700 at 3 hours.

## Cost

Everything here runs on one thread, as WRF does. The EqWeFiC times are for the native tape runner on AMD EPYC 7713 nodes, which other jobs shared; the load is the node's mean load average over the job (128 cores).

| Step | Wall time | CPU time | Peak memory | Measured with |
| --- | --- | --- | --- | --- |
| `make build` (`JOBS=16`) | about 15 min | | 3.8 GB | this example, `esm` 10 min, WRF 4 min, WPS 1 min |
| `make data` | about 35 min | | | this example, network-bound (28 GB of ERA5 from AWS at about 1 file a minute) |
| `make inputs` | 7 min | 6 min | 0.9 GB | this example, WPS, `real.exe` and the one-step `wrf.exe` |
| `make plan`, 3 h | 1 h 30 min | 5281 s | 103.3 GB | this example, load 10 |
| `make run`, 3 h | 48 min | 2749 s | 61.9 GB | this example, load 23, with `make compare` (262 s loading the plan, 2598 s integrating) |
| `make run`, 30 min | 14 min | 775 s | 61.9 GB | this example, load 63, with `make compare` |
| `make reference`, 3 h | 4 min | 221 s | 1.0 GB | this example, load 24 |
| `make plan`, 24 h | 2 h 10 min | | 103 GB | committed run c (job 13233108), load 56 |
| `make run`, 24 h | 18 h 50 min | 64,936 s | 149 GB | committed run c (job 13233108), load 56 |
| `make reference`, 24 h | 14 min | 779 s | 0.9 GB | committed reference on an Intel Xeon 8358 |

The 24-hour rows are the committed run c, which used the binary EarthSciAST `1407a14c2` + #1053 with the EarthSciIntegrator of 2026-12-15; this example's pins are later commits on the same main branches. On that binary the 3-hour run took 2 h 31 min (8274 s of CPU) and 144 GB at load 60, three times this example's time and more than twice its memory. The pinned EarthSciAST adds [#1058](https://github.com/EarthSciML/EarthSciAST/pull/1058), which tiles the taped right-hand sides by column; that is the likely source of the difference, though it was not measured on its own. The 24-hour run has not been repeated on the pinned commits, so expect it to take less than the time and memory shown. A plan's cost hardly depends on the run length (the 30-minute plan took 1 h 42 min and 101 GB), and planning, not the run, sets the memory needed.

Planning costs more than it did: EarthSciAST `303c9a36a` planned the stage before cumulus in 51 minutes and 58.5 GB. The increase came with EarthSciIntegrator [#232](https://github.com/EarthSciML/EarthSciIntegrator/pull/232) (what observed arguments' definitions read at other cells), and a fix is in progress; EarthSciAST #1053 already took a third off it.

The build directory holds about 70 GB after a 3-hour run and its reference: 59 GB of input data (the geography archive and its unpacked tree, and ERA5), 3 GB of sources and binaries, 1.2 GB of plan, 1.4 GB of EqWeFiC output and 4.5 GB of WRF history.

## XLA compiler

`make run-xla` integrates the same case and plan with every operator's right-hand side compiled by XLA (`esm run --compiler xla`) instead of the native tape. It uses a second CLI, built in `.build/target-xla` by `build-cli-xla.sh`. That CLI's EarthSciAST is the pinned main commit plus two changes, from the `xla-sweep-atan` branch of the ctessum-claude fork. The first is [EarthSciAST #1067](https://github.com/EarthSciML/EarthSciAST/pull/1067), which lowers recurrence sweeps to XLA; without it the surface layer's secant iteration (`Sfc.secant`) is refused under `--compiler xla`. The second is [EarthSciAST #1072](https://github.com/EarthSciML/EarthSciAST/pull/1072), which writes `atan` so that xla_extension 0.11.0 computes it correctly (below). EarthSciASTDiff and EarthSciIntegrator are the native pins.

The build downloads the prebuilt XLA CPU library, checks its checksum, and generates the library's bindings with bindgen, so it also needs libclang. The library is xla_extension 0.11.0, the version EarthSciAST's `scripts/fetch-xla-extension.sh` installs, pinned in the Makefile with its checksum. Its CPU backend rewrites `atan2(y, 1)` as `atan(y)` and then calls the vectorized f64 `atan` kernel with the wrong calling convention on AVX hosts, so most lanes come back wrong or NaN ([openxla/xla#49479](https://github.com/openxla/xla/issues/49479), fixed upstream after 0.11.0 was built). EarthSciAST spelled `atan(x)` as `atan2(x, 1)`. In this case that broke the surface layer's convective stability function, and the land state (`Land.cmc`) went non-finite in the first step. #1072 writes `atan` in a form XLA does not rewrite. Without it, use xla_extension 0.10.0. On Ubuntu, install it with `sudo apt-get install libclang-dev`.

The compiler changes how each operator's right-hand side is evaluated, not the plan, and the run config needs no change. `make plan-xla` therefore copies the native plan with its output sinks moved to `.build/out-xla-<minutes>min` (`retarget_plan.py`), so it does not plan again. `make compare-xla` writes the same tables as `make compare` to `.build/compare-xla-<minutes>min`.

| Command | Result |
| --- | --- |
| `make build-xla` | Builds `.build/target-xla/release/esm` |
| `make plan-xla` | Copies the plan to `.build/plan-xla-<minutes>min` |
| `make run-xla` | Writes the forecast to `.build/out-xla-<minutes>min` |
| `make compare-xla` | Compares it with WRF in `.build/compare-xla-<minutes>min` |

The Makefile sets `XLA_FLAGS=--xla_cpu_multi_thread_eigen=false`, which keeps XLA on one thread like the other runs.

### XLA cost and accuracy

Measured with the previous XLA pins (EarthSciAST `21e6dfcce` without #1072, xla_extension 0.10.0), on one thread on an AMD EPYC 7713 node at load 99, in one job that ran `make build-xla run-xla compare-xla` (job 13274907):

| Step | Wall time | Peak memory | Native tape, for comparison |
| --- | --- | --- | --- |
| `make build-xla` (`JOBS=16`) | 11 min | | |
| `make run-xla`, 3 h | 1 h 53 min (572 s loading the plan, 6227 s integrating) | 128 GB | 48 min (262 s, 2598 s), 61.9 GB |

So XLA integrates 2.4 times slower than the native tape here, and needs twice its memory. Nearly all of the extra time is in two operators without a recurrence, the New Tiedtke cumulus capture (77 s a call, once per 180 s step, 4622 s in all) and the radiation capture (65 s a call, every 30 min). Both are huge straight-line programs, and the time is spent inside XLA's generated CPU kernels. The surface layer's secant sweep, the one recurrence in the plan, costs 0.31 s a call (`lsm/rhs`). These figures come from `ESI_PROFILE=1`.

Accuracy:
- **One step (180 s), against the native run.** The two runs agree to round-off in the dynamics (U 8e-13, W 3e-12, MU 9e-14 of each field's maximum) and in the land surface and surface layer (T_sk 7e-15, u* 5e-14). Water vapour differs by 4e-5 and θ_m by 1e-5, from a few upper-level columns where the ice microphysics takes the other side of a threshold.
- **Three hours.** Those differences grow the way any perturbation does in convection: W 0.26 and q_v 5e-2 of each field's maximum by 3 h. Against WRF, the XLA run's errors match those in the native run's `make compare` tables to two digits at every hour up to 2 h. At 3 h they are U 8.2e-2, V 0.14, W 0.36, θ_m 5.6e-3, MU 1.8e-2 and q_v 8.2e-2.
- **The current pins (xla_extension 0.11.0 with #1072).** A 3-hour run (job 13284686) stayed finite throughout. Against WRF, its errors match the 0.10.0 run's to two digits at 1 and 2 h. At 3 h they are U 8.3e-2, V 0.14, W 0.33, θ_m 5.6e-3, MU 1.8e-2 and q_v 7.1e-2, within the native and 0.10.0 runs' spread.

**0.11.0 against 0.10.0, same node.** These are timed on one pinned core per run, inside a single Slurm allocation each. The binaries are:

- 0.10.0 without #1072: EarthSciAST `21e6dfcce` built against 0.10.0;
- 0.10.0 with #1072: `455e3f04a` built against 0.10.0;
- 0.11.0 with #1072: `455e3f04a` built against 0.11.0, the pinned build.

On a shared node (`ccc0291`, AMD EPYC 7713, load average 55–79, job 13293664), two 3-hour runs ran back to back:

| | 0.10.0 without #1072 | 0.11.0 with #1072 |
| --- | --- | --- |
| Loading the plan, wall | 1261 s | 1504 s |
| Integrating, wall | 25878 s | 27896 s |
| Integrating, CPU | 24448 s | 24723 s |
| Peak memory | 128.6 GB | 129.0 GB |
| Cumulus capture, per call (60 calls) | 333 s | 365 s |
| Radiation capture, per call (6 calls) | 329 s | 325 s |
| `lsm/rhs`, per call (1201 calls) | 590 ms | 685 ms |
| `lsm/held`, per call (601 calls) | 103 ms | 251 ms |

Integration CPU differs by 1.1%. The wall times and per-call times are inflated by the node's load: this node's cumulus capture took 333 s a call against 77 s in the run above.

On a quieter node (`ccc0360`, load average 7–13, job 13308757), all three binaries ran one 180-second step, back to back, with the first repeated at the end:

| | 0.10.0 without #1072 (×2) | 0.10.0 with #1072 | 0.11.0 with #1072 |
| --- | --- | --- | --- |
| Loading the plan | 1011 s, 954 s | 996 s | 1022 s |
| Integrating one step | 475 s, 470 s | 467 s | 490 s |
| Cumulus capture | 218 s, 216 s | 213 s | 238 s |
| Radiation capture | 220 s, 220 s | 217 s | 215 s |
| `lsm/jac` | 93 s, 93 s | 96 s | 66 s |
| `lsm/held`, per call (11 calls) | 66 ms, 32 ms | 66 ms | 680 ms |
| Peak memory | 102–104 GB | 103 GB | 103 GB |

So #1072's form of `atan` costs nothing measurable: 0.10.0 runs within its own run-to-run spread with and without it. 0.11.0 is a few percent slower to integrate. Its cumulus capture takes about 9% longer and its land surface's held program is slower per call, while its land Jacobian is about 30% faster. Loading takes about as long on either version.

## Another runner

`make run` uses EarthSciIntegrator's native tape runner (`esm run`), and `make run-xla` the XLA compiler. A further runner of the same plan, such as a `make run-julia`, fits beside them the way `make run-xla` does: its own output directory under `.build` and its own completion marker, a `compare-julia` target that points `STORE` at its output, and `.NOTPARALLEL` if it writes the plan's output store.
