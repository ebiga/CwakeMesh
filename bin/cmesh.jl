# C-mesh generator command line: julia --project=<FPmesh> <FPmesh>/bin/cmesh.jl AIRFOIL OUTPUT [options] (--help)
using FPmesh

try
    FPmesh.main(ARGS)
catch e
    e isa ArgumentError || rethrow()
    println(stderr, e.msg)
    exit(1)
end
