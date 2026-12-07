# Thunderstorm animation

`animate.jl` makes a slide animation comparing the idealized supercell thunderstorm simulated by WRF and by EarthSciML. It draws the EarthSciML storm in 3-D, the two runs' radar-like maps side by side, the difference between those maps, and how far apart the two runs drift over the two hours.

## Making it

The script reads the two CF NetCDF files that `tools/storm_to_cf.py` writes. `make compare` in `examples/thunderstorm` creates them as `.build/esm.nc` and `.build/wrf.nc`, which are the defaults.

```sh
cd examples/thunderstorm
julia --project=viz -e 'using Pkg; Pkg.instantiate()'    # first time only
julia --project=viz viz/animate.jl                        # or: viz/animate.jl <esm.nc> <wrf.nc> <outdir>
julia --project=viz viz/animate.jl --still 30,85          # stills only, for checking the look
```

The run writes the following files to `.build/anim/` (or `<outdir>`).

| File | Contents |
| --- | --- |
| `thunderstorm.webm` | VP9 video, 1920 × 960, 24 frames/s, about 10 s |
| `thunderstorm.mp4` | The same video in H.264 |
| `poster.png` | The 85-minute frame, to show before the video starts |
| `frames/` | The individual PNG frames |

Rendering is headless. The script uses GLFW's null platform and Mesa's software OpenGL, so it needs neither a display nor a GPU. The whole render takes about 9 minutes and 6 GB of RAM. Most of that goes to reading the files and building the 3-D surfaces for all 121 outputs; each frame takes a fraction of a second.

To put the video in an HTML slide:

```html
<video autoplay muted loop playsinline poster="poster.png">
  <source src="thunderstorm.webm" type="video/webm">
  <source src="thunderstorm.mp4" type="video/mp4">
</video>
```

The background colour is `#1A1F2B`, a very dark blue-grey that matches the slide. Change `BG` at the top of the script if the deck uses a different colour.

## What the animation shows (for non-meteorologists)

### The storm

The simulation starts from a warm, humid bubble of air in a calm, unstable atmosphere. The wind changes direction and speed with height. The bubble rises, cools and condenses into cloud, and over about half an hour it grows into a **supercell**: a long-lived, rotating thunderstorm of the kind that produces large hail and tornadoes. The changing wind makes the storm split into two halves that move apart. The domain is 80 km × 80 km, and the model top is 20 km. The storm drifts east and reaches the domain's eastern edge after about an hour, so part of it leaves the picture.

Both models solve the same equations for wind, temperature, pressure, the turbulent kinetic energy that sets the small-scale mixing, and six kinds of water: vapour, cloud droplets, rain, ice crystals, snow, and graupel (soft hail). WRF is the established Fortran weather model. EarthSciML is the new system, in which the same physics is written as equations and compiled.

### Left: the storm in 3-D (EarthSciML run)

- **Translucent white** marks cloud: anywhere with at least 0.1 g of cloud droplets, ice or snow per kg of air. The flat, spreading top is the **anvil**, where the rising air hits the stable stratosphere and spreads out.
- **Orange** marks heavy precipitation: at least 3 g of rain or graupel per kg of air. These are the storm's rain and hail shafts.
- Heights are stretched 2.5 times, so the storm, which is 15 km tall and tens of km wide, shows its vertical structure.
- The camera makes one full turn during the video. The clock in the corner gives the simulated time, from 0 to 120 minutes in 1-minute steps.

### Top right: what a weather radar would see

The two maps show **composite reflectivity**, the quantity a weather radar measures, viewed from above. Reflectivity is measured in **dBZ**, a logarithmic scale for how strongly rain and hail scatter the radar beam. Brighter means heavier precipitation. Above about 50 dBZ means very heavy rain or hail. Echoes weaker than 5 dBZ are not drawn. Both maps are computed the same way from each model's rain, snow and graupel.

The **WRF** and **EarthSciML** maps should look the same, and they do by eye throughout.

### Top right, third map: EarthSciML − WRF

This map shows the reflectivity difference between the two runs at each point, in decibels. The colour scale is logarithmic and fixed for the whole video:

- **Background colour** means a difference smaller than one millionth of a decibel, or no echo in either run.
- **Blue** means EarthSciML is weaker; **orange** means it is stronger. Paler colours mean larger differences, up to 10 dB at the ends of the scale.

Early in the storm the map is nearly empty. Later it fills with speckle, and the next panel explains why.

### Bottom right: how far apart the runs are over time

The vertical axis is logarithmic: each labelled step is a factor of 1000. Every line is a **relative difference**: a difference between the runs divided by the size of the quantity itself. For example, 10⁻³ means the runs differ by 0.1 %.

- **Max abs. difference** (12 thin blue lines, one per model field: the three wind components, temperature, pressure-related fields and the six water types). Each line takes the single grid point where the two runs disagree most, anywhere in the 3-D domain. That difference is divided by the field's largest value. It is the strictest available comparison.
- **Peak updraft** (orange) is the difference in the storm's strongest upward wind, which is a key measure of storm intensity.
- **Precipitating water mass** (green) is the difference in the total mass of rain, snow and graupel in the domain.

### How to read it

The two runs start from the same initial state, and for the first half hour they agree to a few parts in a hundred thousand or better, close to the rounding error of the computer's arithmetic. (A single early spike near 10 minutes in the graupel line is the first few graupel particles forming: the field's largest value is still tiny, so the ratio is large.) The worst-point differences then grow steadily. They reach about 0.1 % in the winds and 0.3 % in the rain and ice after an hour, and at two hours 2–3 % in the winds and 10–60 % in the rain, ice and graupel.

This growth is expected and does not mean either model is wrong. Thunderstorms are **chaotic**: tiny differences, such as the order in which a computer adds numbers, are amplified by the turbulent updrafts until individual gusts and rain cells sit in slightly different places. This is the "butterfly effect" that limits weather forecasting in general. Any change that perturbs the rounding, such as a different compiler or processor count, makes even two WRF runs diverge in this way.

What matters for whether the two systems compute the same physics is that the **storm as a whole** stays the same:

| Time | Peak updraft, WRF / EarthSciML | Total precipitating water, relative difference |
| --- | --- | --- |
| 30 min | 42.79 / 42.79 m/s | 0.000004 % |
| 60 min | 44.66 / 44.66 m/s | 0.0003 % |
| 90 min | 56.75 / 56.76 m/s | 0.009 % |
| 120 min | 34.07 / 34.07 m/s | 0.03 % |

The orange and green lines in the panel stay one to three factors of ten below the worst-point lines for the whole two hours. The difference map reflects the same pattern: late in the run, individual radar pixels differ, but the two side-by-side maps still look the same.

## Notes on the method

- Reflectivity is a proxy computed in the script, not WRF's own diagnostic. It assumes Rayleigh scattering from exponential size distributions with WSM6's fixed intercept parameters and particle densities. Air density comes from hydrostatic balance, starting at 1000 hPa at the surface. The same calculation is applied to both runs, so the difference panel compares like with like.
- Temperature differences are measured relative to the departure from 300 K, as in `tools/storm_to_cf.py compare`.
- The animation shows the models' 1-minute output only. Each output is held for two frames (1/12 s) while the camera keeps turning, and no frames are interpolated between outputs. The script picks the hold so the video lasts about 10 s, so coarser output gets a longer hold.
- The precipitating-water difference in the table is the domain sum of the rain, snow and graupel mixing ratios at each output, compared between the runs.
