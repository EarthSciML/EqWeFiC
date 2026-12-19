# Plan a run config with EarthSciIntegrator.jl's planner and write the plan.
# usage: julia --project=<env> plan.jl <run config> <plan dir>
using EarthSciIntegrator
config, out = ARGS
t0 = time()
draft = EarthSciIntegrator.plan(config)
rm(out; force = true, recursive = true)
EarthSciIntegrator.write_plan(draft, out)
println("planned in ", round(time() - t0; digits = 1), " s, peak RSS ", round(Sys.maxrss() / 2^30; digits = 2), " GiB")
