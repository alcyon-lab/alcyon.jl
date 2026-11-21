# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation), julia/Test/runAllTests.jl
# (upstream's runner; alcyon runs the scripts from ../runtests.jl).
include("DataSetTest.jl")
include("IntervalCheckTest.jl")
include("../polynomial_utility.jl")   # consolidation step 2: moved
include("PolynomialWithRootsTest.jl")
include("RootGeneratorTest.jl")

