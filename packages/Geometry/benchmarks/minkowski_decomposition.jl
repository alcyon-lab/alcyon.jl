# Benchmarks of the Minkowski decomposition (CalculateSummands), from MinkowskiDecomposition (İsmail Tapan,
# https://gitlab.com/ismltpn/minkowski-decomposition, GPL-3.0, see
# packages/Geometry/MinkowskiDecomposition/LICENSE). Standalone script, not loaded by alcyon.
# Consolidation step 3: moved from packages/Geometry/MinkowskiDecomposition/ (git mv); the
# package MinkowskiDecomposition is now part of alcyon.Geometry and reached through the
# deprecated alias module alcyon.Geometry.MinkowskiDecomposition. Needs, besides alcyon, the
# packages loaded below (not dependencies of alcyon).
using alcyon
using alcyon.Geometry.MinkowskiDecomposition
using BenchmarkTools

using CDDLib
using LRSLib
using GLPK
using Polyhedra

using Logging

# disable logging for benchmarks
Logging.disable_logging(Logging.Error)

suite = BenchmarkGroup()

availableLibraries = [
    "CDDLib.Library(:exact)" => CDDLib.Library(:exact),
    "CDDLib.Library(:float)" => CDDLib.Library(:float),
    "LRSLib.Library()" => LRSLib.Library(GLPK.Optimizer),
]

examples = [
    "2d5m" => ([
            [1 0]
            [-1 0]
            [1 1]
            [0 -1]
            [-1 1]
        ], [6, -2, 11, -1, 3]),
    "2d6m" => ([
            [0 1]
            [-1 -1]
            [-1 0]
            [0 -1]
            [1 0]
            [1 1]
        ], [2, 1, 1, 1, 2, 3]),
    "3d10m" => ([
            [0 1 1]
            [1 0 1]
            [1 0 0]
            [0 1 0]
            [0 0 -1]
            [0 0 1]
            [0 -1 0]
            [0 -1 1]
            [-1 0 0]
            [-1 0 1]
        ], [4, 4, 3, 3, 0, 2, 0, 1, 0, 1]),
    "4d6m" => (-[
            [0 0 1 0]
            [-1 -1 -1 1]
            [-1 1 -1 -1]
            [1 0 0 0]
            [1 1 1 1]
            [-1 -1 -1 -1]
        ], [0, 1, 1, 0, -1, 3]),
    "10d12m" => ([
            [-1 -1 -1 -1 -1 -1 -1 -1 9 -1]
            [-1 -1 -1 -1 -1 -1 -1 -1 -1 9]
            [-1 -1 -1 -1 -1 -1 -1 9 -1 -1]
            [-1 -1 -1 -1 -1 -1 9 -1 -1 -1]
            [-1 -1 -1 -1 -1 9 -1 -1 -1 -1]
            [-1 -1 -1 -1 9 -1 -1 -1 -1 -1]
            [-1 -1 -1 9 -1 -1 -1 -1 -1 -1]
            [-1 -1 9 -1 -1 -1 -1 -1 -1 -1]
            [-1 9 -1 -1 -1 -1 -1 -1 -1 -1]
            [9 -1 -1 -1 -1 -1 -1 -1 -1 -1]
            [1 1 1 1 1 1 1 1 1 1]
            [-1 -1 -1 -1 -1 -1 -1 -1 -1 -1]
        ], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -1, 11])
]


for libPair in availableLibraries
    libname = libPair[1]
    lib = libPair[2]
    suite[libname] = BenchmarkGroup()
    for example in examples
        examplename = example[1]
        A, b = example[2]
        bench = @benchmarkable CalculateSummands($A, $b, $lib) evals = 5
        suite[libname][examplename] = bench
    end
end

tune!(suite)

res = run(suite)

for group in res
    libname = group[1]
    for bench in group[2]
        examplename = bench[1]
        result = bench[2]
        println("--- Result For $libname $examplename ---")
        io = IOBuffer()
        show(io, "text/plain", result)
        s = String(take!(io))
        println(s)
        println("--- ---")
    end
end
