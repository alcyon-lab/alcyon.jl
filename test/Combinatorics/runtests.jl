# Tests of alcyon.Combinatorics (src/Combinatorics), one file per topic, each run in its own
# module (they define top-level helpers):
#   generating_functions.jl   cone_sum (Brion's theorem for polytopes, the lattice points and the
#                             simplification by sparse interpolation are tested in Geometry and
#                             Algebra since the concept-placement pass)
#   latte.jl                  the LattE `.rat` parser (signed coefficients) and writer, compared
#                             with Brion; H-representations
#   compat.jl                 the deprecated alias module alcyon.Geometry.GFPolyhedraArithmetic
#                             (the former tests of GFPolyhedraArithmetic; gfpolyhedraarithmetic.jl
#                             until the concept-placement pass)
#   polyhedral_omega.jl       Polyhedral Omega, solve(::LinearSystem{ZZ,NN}) (with
#                             polyhedral_omega_prototype.jl and prototype_cases.jl; in
#                             test/LinearAlgebra until the concept-placement pass; the tests with
#                             an objective are in test/Optimization since 2026)
#   polyhedral_omega_symbolics.jl  the Symbolics.jl output (`output = :symbolics`; the former
#                             tests of the Symbolics.jl version of İsmail Tapan's Polyhedral
#                             Omega implementation)
#   polyhedral_omega_parametric.jl  a symbolic right-hand side, solve(::LinearSystem{SymbolicZZ,NN},
#                             values) (2026), compared with the numeric solve
# Written for alcyon (2026) by Zafeirakis Zafeirakopoulos; the topic files name the authors of
# the tested code.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

for f in ("generating_functions.jl", "latte.jl", "compat.jl", "polyhedral_omega.jl",
          "polyhedral_omega_symbolics.jl", "polyhedral_omega_parametric.jl")
    m = Module(Symbol("Combinatorics_test_", splitext(f)[1]))
    Core.eval(m, :(include(p::AbstractString) = Base.include($m, p)))
    @testset "test/Combinatorics/$f" begin
        Base.include(m, joinpath(@__DIR__, f))
    end
end

@testset "complexes" begin
    C = alcyon.Combinatorics
    @test isabstracttype(C.AbstractComplex)
    @test C.PolyhedralComplex === alcyon.Geometry.AbstractPolyhedralComplex
    @test alcyon.Geometry.PolyhedralFan <: C.PolyhedralComplex
    # concept-placement pass: the complexes are alcyon.Geometry's (complexes.jl), where the
    # polyhedral complexes are complexes; the Combinatorics names are the same bindings
    @test C.AbstractComplex === alcyon.Geometry.AbstractComplex
    @test alcyon.Geometry.AbstractPolyhedralComplex <: C.AbstractComplex
    @test alcyon.Geometry.PolyhedralFan() isa C.AbstractComplex
    @test :AbstractComplex in names(C) && :PolyhedralComplex in names(C)
end
