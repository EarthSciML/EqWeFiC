# Loaded by the benchmark (`julia -L`) before tools/run_plan.jl: the thread counts the runner runs with.
using LinearAlgebra
println(
    stderr, "bench: julia threads ", Threads.nthreads(:default), " default, ", Threads.nthreads(:interactive),
    " interactive; BLAS threads ", BLAS.get_num_threads()
)
flush(stderr)
