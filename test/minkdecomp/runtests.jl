# Test entry point of the alternative Minkowski decomposition / chamber complex of XLVII-47
# (packages/Geometry/alternatives/, not loaded by alcyon), in its own environment (this folder):
#   test/jl.sh --project=test/minkdecomp test/minkdecomp/runtests.jl
# The tests are in packages/Geometry/alternatives/test/runtests.jl (consolidation step 3).
include(joinpath(@__DIR__, "..", "..", "packages", "Geometry", "alternatives", "test", "runtests.jl"))
