# Run a plan with EarthSciIntegrator.jl's runtime, which builds each derived
# document with EarthSciAST.jl's native compiler. The plan's output sinks
# write the forecast snapshots.
# usage: julia --project=<env> run.jl <plan dir>
using EarthSciIntegrator
dir = only(ARGS)
gib() = round(Sys.maxrss() / 2^30; digits = 2)
t0 = time()
run, _ = EarthSciIntegrator.build_plan_run(dir)
t1 = time()
println("built the run in ", round(t1 - t0; digits = 1), " s, peak RSS ", gib(), " GiB")
EarthSciIntegrator.forward!(run)
t2 = time()
println("integrated in ", round(t2 - t1; digits = 1), " s, peak RSS ", gib(), " GiB, ", run.retcode)
run.retcode == "Success" || error("the run failed: $(run.failure)")
