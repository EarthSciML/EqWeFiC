# Animate the thunderstorm example: the EarthSciML storm in 3-D, WRF and EarthSciML composite reflectivity side
# by side, their difference, and the relative difference between the two runs over time.
#
#     julia --project=viz viz/animate.jl [esm.nc] [wrf.nc] [outdir] [--still MINUTES[,MINUTES...]]
#
# Inputs are the CF files from tools/storm_to_cf.py (`make compare` writes .build/esm.nc and .build/wrf.nc, the
# defaults). Writes <outdir>/thunderstorm.{mp4,webm} and <outdir>/poster.png (default .build/anim). With --still it
# writes only <outdir>/still_<MINUTES>.png for each time. Rendering is headless (GLFW's null platform with Mesa's software EGL).

haskey(ENV, "JULIA_GLFW_PLATFORM") || (ENV["JULIA_GLFW_PLATFORM"] = "null")
haskey(ENV, "LIBGL_ALWAYS_SOFTWARE") || (ENV["LIBGL_ALWAYS_SOFTWARE"] = "1")
haskey(ENV, "EGL_PLATFORM") || (ENV["EGL_PLATFORM"] = "surfaceless")

using GLMakie, NCDatasets, Meshing, GeometryBasics, FFMPEG_jll, Printf

# ---------------------------------------------------------------------------------------------------- arguments
args = copy(ARGS)
still = nothing
if (i = findfirst(==("--still"), args)) !== nothing
    still = parse.(Float64, split(args[i+1], ",")); deleteat!(args, i:i+1)
end
here = dirname(@__DIR__)  # examples/thunderstorm
esm_path = length(args) >= 1 ? args[1] : joinpath(here, ".build", "esm.nc")
wrf_path = length(args) >= 2 ? args[2] : joinpath(here, ".build", "wrf.nc")
outdir   = length(args) >= 3 ? args[3] : joinpath(here, ".build", "anim")
mkpath(outdir)

# ---------------------------------------------------------------------------------------------------- style
const BG     = colorant"#1A1F2B"   # slide background (very dark blue-grey)
const GROUND = colorant"#262D3C"
const INK    = colorant"#E8E9EB"   # labels
const MUTED  = colorant"#9AA3B2"   # ticks, WRF label
const ORANGE = colorant"#FF5F05"   # Illinois Orange: EarthSciML
const BLUE   = colorant"#3E9BE0"
const GREEN  = colorant"#2FB88A"
const W, H   = 1920, 960
const FPS, DURATION = 24, 10.0     # frames per second; target video length (s)

# ---------------------------------------------------------------------------------------------------- physics constants
const G, CP, RD, P0 = 9.81, 1004.5, 287.0, 1.0e5
const T0 = 300.0                    # storm_to_cf.py compares theta_m as a perturbation from 300 K
# Rayleigh reflectivity of exponential size distributions with WSM6's fixed intercepts and densities (a proxy:
# WSM6's snow intercept is temperature dependent, and ice species use the dry-ice dielectric factor).
const N0 = (r = 8e6, s = 2e6, g = 4e6)
const RHO = (r = 1000.0, s = 100.0, g = 500.0)
zfac(n0, rx, ice) = 720e18 / (π * rx)^1.75 / n0^0.75 * (ice ? 0.176 / 0.93 * (rx / 1000)^2 : 1.0)
const ZF = (r = zfac(N0.r, RHO.r, false), s = zfac(N0.s, RHO.s, true), g = zfac(N0.g, RHO.g, true))
const DBZ_MIN = 5.0                 # echoes weaker than this are not drawn

# ---------------------------------------------------------------------------------------------------- reading
rd(ds, k) = Float64.(coalesce.(ds[k][:, :, :, :], NaN))          # (x, y, level, time)
rd2(ds, k) = Float64.(coalesce.(ds[k][:, :, :], NaN))            # (x, y, time)

"Air density on mass levels from hydrostatic balance, starting at 1000 hPa at the surface."
function density(thm, qv, zw)
    nx, ny, nz = size(thm)
    ρ = similar(thm)
    @inbounds for j in 1:ny, i in 1:nx
        πw = 1.0
        for k in 1:nz
            zc = 0.5 * (zw[i, j, k] + zw[i, j, k+1])
            πc = πw - G / (CP * thm[i, j, k]) * (zc - zw[i, j, k])
            Tv = thm[i, j, k] * πc * (1 + 0.61qv[i, j, k]) / (1 + 1.608qv[i, j, k])
            ρ[i, j, k] = P0 * πc^(CP / RD) / (RD * Tv)
            πw -= G / (CP * thm[i, j, k]) * (zw[i, j, k+1] - zw[i, j, k])
        end
    end
    ρ
end

dbz(ρ, qr, qs, qg) = 10log10(max(ZF.r * max(ρ * qr, 0)^1.75 + ZF.s * max(ρ * qs, 0)^1.75 +
                                 ZF.g * max(ρ * qg, 0)^1.75, 1e-3))

"Composite (column-maximum) reflectivity and column precipitating-water mass for every output."
function radar(ds)
    thm, qv, z = rd(ds, "theta_m"), rd(ds, "qv"), rd(ds, "z")
    qr, qs, qg = rd(ds, "qr"), rd(ds, "qs"), rd(ds, "qg")
    nx, ny, nz, nt = size(qr)
    cref = fill(-30.0, nx, ny, nt)
    mass = zeros(nt)
    for t in 1:nt
        ρ = density(view(thm, :, :, :, t), view(qv, :, :, :, t), view(z, :, :, :, t))
        @inbounds for k in 1:nz, j in 1:ny, i in 1:nx
            d = dbz(ρ[i, j, k], qr[i, j, k, t], qs[i, j, k, t], qg[i, j, k, t])
            cref[i, j, t] = max(cref[i, j, t], d)
            mass[t] += ρ[i, j, k] * (qr[i, j, k, t] + qs[i, j, k, t] + qg[i, j, k, t]) * (z[i, j, k+1, t] - z[i, j, k, t])
        end
    end
    cref, mass
end

"max|esm - wrf| / max|wrf| for each field (the storm_to_cf.py compare measure), and the peak updrafts."
function differences(E, Wf)
    keys = ("u", "v", "w", "theta_m", "ph", "qv", "qc", "qr", "qi", "qs", "qg")
    rel = Dict{String,Vector{Float64}}()
    for k in keys
        a, b = rd(E, k), rd(Wf, k)
        k == "theta_m" && (a .-= T0; b .-= T0)
        rel[k] = [(s = maximum(abs, selectdim(b, 4, t)); s == 0 ? NaN :
                   maximum(abs, selectdim(a, 4, t) .- selectdim(b, 4, t)) / s) for t in axes(a, 4)]
    end
    a, b = rd2(E, "mu"), rd2(Wf, "mu")
    rel["mu"] = [maximum(abs, a[:, :, t] .- b[:, :, t]) / maximum(abs, b[:, :, t]) for t in axes(a, 3)]
    we, ww = rd(E, "w"), rd(Wf, "w")
    wmax_e = [maximum(selectdim(we, 4, t)) for t in axes(we, 4)]
    wmax_w = [maximum(selectdim(ww, 4, t)) for t in axes(ww, 4)]
    rel, wmax_e, wmax_w
end

"Cloud (qc+qi+qs) and precipitation (qr+qg) on a regular height grid, for the isosurfaces."
function regular(ds, zgrid)
    z = rd(ds, "z")
    qc, qi, qs, qr, qg = rd(ds, "qc"), rd(ds, "qi"), rd(ds, "qs"), rd(ds, "qr"), rd(ds, "qg")
    nx, ny, nz, nt = size(qc)
    cloud = zeros(Float32, nx, ny, length(zgrid), nt); precip = similar(cloud)
    @inbounds for t in 1:nt, j in 1:ny, i in 1:nx
        zc = [0.5 * (z[i, j, k, t] + z[i, j, k+1, t]) for k in 1:nz]
        k = 1
        for (m, zz) in enumerate(zgrid)
            zz < zc[1] && (zz = zc[1])
            zz > zc[end] && continue
            while k < nz - 1 && zc[k+1] < zz; k += 1; end
            f = (zz - zc[k]) / (zc[k+1] - zc[k])
            lerp(q) = (1 - f) * q[i, j, k, t] + f * q[i, j, k+1, t]
            cloud[i, j, m, t] = lerp(qc) + lerp(qi) + lerp(qs)
            precip[i, j, m, t] = lerp(qr) + lerp(qg)
        end
    end
    cloud, precip
end

println("reading ", esm_path, " and ", wrf_path)
E, Wf = NCDataset(esm_path), NCDataset(wrf_path)
tmin = Float64.(E["time"].var[:]) ./ 60
@assert tmin ≈ Float64.(Wf["time"].var[:]) ./ 60 "the two runs must have the same output times"
xkm = Float64.(E["x"][:]) ./ 1000; ykm = Float64.(E["y"][:]) ./ 1000
dx = xkm[2] - xkm[1]
nt = length(tmin)
const HOLD = max(1, round(Int, DURATION * FPS / nt))  # frames each output is held (2 for 1-minute output)

cref_e, mass_e = radar(E)
cref_w, mass_w = radar(Wf)
rel, wmax_e, wmax_w = differences(E, Wf)
const ZTOP = 16.0                                # km shown in 3-D
zgrid = collect(0.0:250.0:ZTOP*1000)
cloud, precip = regular(E, zgrid)
close(E); close(Wf)

# ---------------------------------------------------------------------------------------------------- 3-D meshes
const Q_CLOUD, Q_PRECIP = 1e-4, 3e-3             # kg/kg isosurfaces (0.1 and 3 g/kg)
const ZEX = 2.5                                  # vertical exaggeration
function isomesh(q, iso)
    xs = range(xkm[1], xkm[end], length = size(q, 1)); ys = range(ykm[1], ykm[end], length = size(q, 2))
    zs = range(0.0, ZTOP * ZEX, length = size(q, 3))
    v, f = isosurface(q, MarchingCubes(iso = Float32(iso)), xs, ys, zs)
    pts = [Point3f(p...) for p in v]
    fcs = [GLTriangleFace(t...) for t in f]
    if isempty(fcs)  # nothing above the threshold yet: one degenerate triangle below the ground
        pts = fill(Point3f(1, 1, -1), 3); fcs = [GLTriangleFace(1, 2, 3)]
        return GeometryBasics.Mesh(pts, fcs; normal = fill(Vec3f(0, 0, 1), 3))
    end
    GeometryBasics.Mesh(pts, fcs; normal = GeometryBasics.normals(pts, fcs))
end
println("meshing")
cloud_m  = [isomesh(view(cloud, :, :, :, t), Q_CLOUD) for t in 1:nt]
precip_m = [isomesh(view(precip, :, :, :, t), Q_PRECIP) for t in 1:nt]

# ---------------------------------------------------------------------------------------------------- difference scale
# Signed logarithmic colour scale for the reflectivity difference: |Δ| from 10^LO to 10^HI dB maps to 0..1.
const LO, HI = -6, 1
slog(d) = abs(d) < 10.0^LO ? 0.0 : sign(d) * min((log10(abs(d)) - LO) / (HI - LO), 1.0)
function diffmap(t)
    d = cref_e[:, :, t] .- cref_w[:, :, t]
    show = (cref_e[:, :, t] .>= DBZ_MIN) .| (cref_w[:, :, t] .>= DBZ_MIN)
    [show[i] ? slog(d[i]) : 0.0 for i in eachindex(d)] |> x -> reshape(x, size(d))
end
masked(c) = [v >= DBZ_MIN ? v : NaN for v in c]
supexp(n) = n < 0 ? "−" * join(Char(Dict('0'=>'⁰','1'=>'¹','2'=>'²','3'=>'³','4'=>'⁴','5'=>'⁵','6'=>'⁶','7'=>'⁷','8'=>'⁸','9'=>'⁹')[c]) for c in string(-n)) :
                    join(Dict('0'=>'⁰','1'=>'¹','2'=>'²','3'=>'³','4'=>'⁴','5'=>'⁵','6'=>'⁶','7'=>'⁷','8'=>'⁸','9'=>'⁹')[c] for c in string(n))
p10(n) = n == 0 ? "1" : n == 1 ? "10" : "10" * supexp(n)

# ---------------------------------------------------------------------------------------------------- figure
set_theme!(theme_dark())
update_theme!(backgroundcolor = BG, textcolor = INK, fontsize = 22,
              Axis = (backgroundcolor = BG, xgridvisible = false, ygridvisible = false,
                      leftspinecolor = MUTED, bottomspinecolor = MUTED, topspinevisible = false,
                      rightspinevisible = false, xtickcolor = MUTED, ytickcolor = MUTED,
                      xticklabelcolor = MUTED, yticklabelcolor = MUTED),
              Colorbar = (tickcolor = MUTED, ticklabelcolor = MUTED, spinewidth = 0, ticklabelsize = 18,
                          labelsize = 20))

fig = Figure(size = (W, H), backgroundcolor = BG, figure_padding = (10, 30, 10, 10))
ti = Observable(1)                       # output index
az = Observable(-0.6π)                   # camera azimuth

# --- 3-D storm (EarthSciML)
# Frame the 3-D view on the part of the domain the cloud ever reaches.
seen = dropdims(any(cloud .> Q_CLOUD; dims = (3, 4)); dims = (3, 4))
ii = findall(vec(any(seen; dims = 2))); jj = findall(vec(any(seen; dims = 1)))
x0, x1 = max(0.0, xkm[first(ii)] - 4), min(xkm[end] + dx / 2, xkm[last(ii)] + 4)
y0, y1 = max(0.0, ykm[first(jj)] - 4), min(ykm[end] + dx / 2, ykm[last(jj)] + 4)
ax3 = Axis3(fig[1:2, 1]; aspect = (x1 - x0, y1 - y0, ZTOP * ZEX) ./ (x1 - x0), perspectiveness = 0.35,
            azimuth = az, elevation = 0.22, viewmode = :fit, protrusions = 0,
            limits = (x0, x1, y0, y1, 0, ZTOP * ZEX), backgroundcolor = BG)
hidedecorations!(ax3); hidespines!(ax3)
ax3.zoom_mult[] = 0.95                           # :fit leaves room for any rotation; zoom in
ax3.xypanelvisible[] = false; ax3.xzpanelvisible[] = false; ax3.yzpanelvisible[] = false
L = xkm[end] + dx / 2
mesh!(ax3, Rect3f(Point3f(x0, y0, -0.05), Vec3f(x1 - x0, y1 - y0, 0.05)); color = GROUND, shading = NoShading)
for g in 10:10:70
    x0 < g < x1 && lines!(ax3, [Point3f(g, y0, 0.01), Point3f(g, y1, 0.01)]; color = (MUTED, 0.12), linewidth = 1)
    y0 < g < y1 && lines!(ax3, [Point3f(x0, g, 0.01), Point3f(x1, g, 0.01)]; color = (MUTED, 0.12), linewidth = 1)
end
mesh!(ax3, lift(t -> precip_m[t], ti); color = ORANGE, shading = true, diffuse = 0.9, specular = 0.2)
mesh!(ax3, lift(t -> cloud_m[t], ti); color = (:white, 0.28), transparency = true, shading = true,
      diffuse = 0.8, specular = 0.05)
Label(fig[1, 1], lift(t -> @sprintf("%d min", round(Int, tmin[t])), ti); tellwidth = false, tellheight = false,
      halign = :left, valign = :top, padding = (20, 0, 0, 10), fontsize = 34, color = INK)
Label(fig[1, 1], "EarthSciML"; tellwidth = false, tellheight = false, halign = :left, valign = :top,
      padding = (20, 0, 0, 58), fontsize = 24, color = ORANGE)

# --- maps
right = fig[1, 2] = GridLayout()
mapax(pos, title, col) = Axis(pos; aspect = DataAspect(), title = title, titlecolor = col, titlesize = 24,
                              titlefont = :regular, xticks = 0:20:60, yticks = 20:20:80,
                              xticklabelsize = 16, yticklabelsize = 16, limits = (0, L, 0, L))
axw = mapax(right[1, 1], "WRF", MUTED)
axe = mapax(right[1, 2], "EarthSciML", ORANGE)
axd = mapax(right[1, 3], "EarthSciML − WRF", INK)
hideydecorations!(axe; ticks = false); hideydecorations!(axd; ticks = false)
dbzmap = cgrad([colorant"#16324D", colorant"#1F5F96", BLUE, colorant"#9FD0F7", colorant"#FFFFFF"])
dmap = cgrad([colorant"#C9E5FB", BLUE, BG, ORANGE, colorant"#FFD3B8"], [0, 0.12, 0.5, 0.88, 1])
hm = heatmap!(axw, xkm, ykm, lift(t -> masked(cref_w[:, :, t]), ti); colormap = dbzmap, colorrange = (DBZ_MIN, 70),
              nan_color = :transparent)
heatmap!(axe, xkm, ykm, lift(t -> masked(cref_e[:, :, t]), ti); colormap = dbzmap, colorrange = (DBZ_MIN, 70),
         nan_color = :transparent)
hd = heatmap!(axd, xkm, ykm, lift(diffmap, ti); colormap = dmap, colorrange = (-1, 1))
Colorbar(right[2, 1:2], hm; vertical = false, flipaxis = false, label = "Composite reflectivity (dBZ)",
         width = Relative(0.7), height = 14, ticks = 10:10:70)
tvals = [-1.0, -(-3 - LO) / (HI - LO), 0.0, (-3 - LO) / (HI - LO), 1.0]
tlabs = ["−" * p10(HI), "−" * p10(-3), "0", p10(-3), p10(HI)]
Colorbar(right[2, 3], hd; vertical = false, flipaxis = false, label = "Δ reflectivity (dB)",
         height = 14, ticks = (tvals, tlabs))
rowgap!(right, 8); colgap!(right, 18)

# --- difference timeline
axt = Axis(fig[2, 2]; yscale = log10, xlabel = "Time (min)", ylabel = "Relative difference",
           xticks = 0:30:120, limits = (0, 120, 1e-9, 1), yticks = (10.0 .^ (-9:3:0), p10.(-9:3:0)),
           yminorticksvisible = false, xlabelsize = 20, ylabelsize = 20)
pos(v) = [x > 0 && isfinite(x) ? x : NaN for x in v]
upto(v) = lift(t -> [i <= t ? v[i] : NaN for i in eachindex(v)], ti)
fieldlines = nothing
for (k, v) in rel
    global fieldlines = lines!(axt, tmin, upto(pos(v)); color = (BLUE, 0.6), linewidth = 1.6)
end
rel_w = pos(abs.(wmax_e .- wmax_w) ./ abs.(wmax_w))
rel_m = pos(abs.(mass_e .- mass_w) ./ mass_w)
lw = lines!(axt, tmin, upto(rel_w); color = ORANGE, linewidth = 3.5)
lm = lines!(axt, tmin, upto(rel_m); color = GREEN, linewidth = 3.5)
vlines!(axt, lift(t -> [tmin[t]], ti); color = (INK, 0.5), linewidth = 1.5)
axislegend(axt, [fieldlines, lw, lm], ["Max abs. difference", "Peak updraft", "Precipitating water mass"];
           position = :lt, framevisible = false, labelsize = 18, labelcolor = INK, padding = (4, 4, 4, 4),
           rowgap = 0, patchsize = (28, 12))

colsize!(fig.layout, 1, Relative(0.47))
rowsize!(fig.layout, 1, Relative(0.47))
colgap!(fig.layout, 30); rowgap!(fig.layout, 20)

# ---------------------------------------------------------------------------------------------------- output
az0 = -0.6π
if still !== nothing
    for m in still
        ti[] = argmin(abs.(tmin .- m))
        path = joinpath(outdir, @sprintf("still_%03d.png", round(Int, tmin[ti[]])))
        save(path, fig; px_per_unit = 1); println("wrote ", path)
    end
else
    frames = joinpath(outdir, "frames"); mkpath(frames)
    nf = nt * HOLD
    for n in 0:nf-1
        ti[] = n ÷ HOLD + 1
        az[] = az0 + 2π * n / nf
        save(joinpath(frames, @sprintf("f%04d.png", n)), fig; px_per_unit = 1)
        n % 30 == 0 && println("frame ", n, " / ", nf)
    end
    ti[] = argmin(abs.(tmin .- 85)); az[] = az0
    save(joinpath(outdir, "poster.png"), fig; px_per_unit = 1)
    pat = joinpath(frames, "f%04d.png")
    run(`$(FFMPEG_jll.ffmpeg()) -y -loglevel error -framerate $FPS -i $pat -c:v libx264 -pix_fmt yuv420p -crf 18 -preset slow
                -movflags +faststart $(joinpath(outdir, "thunderstorm.mp4"))`)
    run(`$(FFMPEG_jll.ffmpeg()) -y -loglevel error -framerate $FPS -i $pat -c:v libvpx-vp9 -pix_fmt yuv420p -crf 30 -b:v 0
                -row-mt 1 $(joinpath(outdir, "thunderstorm.webm"))`)
    println("wrote ", outdir)
end
