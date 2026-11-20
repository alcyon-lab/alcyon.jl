# Tests of alcyon.Combinatorics (packages/Combinatorics), one file per topic, each run in its own
# module (they define top-level helpers):
#   generating_functions.jl   Brion, cube generating functions, lattice-point counting,
#                             simplification by sparse interpolation (consolidation step 4)
#   latte.jl                  the LattE `.rat` parser (signed coefficients) and H-representations
#   gfpolyhedraarithmetic.jl  the deprecated alias module alcyon.Geometry.GFPolyhedraArithmetic
#                             (the former tests of GFPolyhedraArithmetic)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

for f in ("generating_functions.jl", "latte.jl", "gfpolyhedraarithmetic.jl")
    m = Module(Symbol("Combinatorics_test_", splitext(f)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "Combinatorics/test/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end

@testset "complexes" begin
    C = alcyon.Combinatorics
    @test isabstracttype(C.AbstractComplex)
    @test C.PolyhedralComplex === alcyon.Geometry.AbstractPolyhedralComplex
    @test alcyon.Geometry.PolyhedralFan <: C.PolyhedralComplex
end
