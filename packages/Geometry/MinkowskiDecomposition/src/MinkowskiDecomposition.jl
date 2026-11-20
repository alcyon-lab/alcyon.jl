module MinkowskiDecomposition


using CDDLib
# alcyon integration: GLMakie is not loaded here; VisualizeDecomposition is implemented in the
# package extension ext/AlcyonGLMakieExt.jl (loaded by `using GLMakie`).
using LinearAlgebra
using LinearAlgebraX
using Logging
using Polyhedra

include("Helpers.jl")
include("MinkowskiDecompositionPolyhedra.jl")
include("ChamberComplex.jl")

export CalculateSummands
export ChamberComplex
export VisualizeDecomposition

"""
    CalculateSummands(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, [lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=true])

Compute all Minkowski Decompositions of a given, integral d-dimensional polytope ``P = {x ∈ R^d : Ax ≤ b}``

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{<:Real}`: ``b ∈ R^m``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl

# Keyword Arguments
- `ignoreScaling::Bool=false`: option to ignore scaling calculations and adding 0 dimensioned summands
"""
function CalculateSummands(A::Matrix{<:Real}, b::Vector{<:Real}, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false)
    uab = BuildUAb(A, b, lib, ignoreScaling=ignoreScaling)
    summands = BuildSummandsFromUAb(A, b, uab, lib, ignoreScaling=ignoreScaling)
    return summands
end

"""
    VisualizeDecomposition(summands::Array{Polyhedra.Polyhedron}, [lib::Polyhedra.Library=DefaultLib])

Calculate the summands and plot them using Makie.jl. It only works for 2d and 3d polytopes.
The result figure is contains the input polytope, summand polytopes and the sum of the summands.

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d`` where ``d <= 4``
- `b::Polyhedra.Vector{<:Real}`: ``b ∈ R^m``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl

# Keyword Arguments
- `ignoreScaling::Bool=false`: option to ignore scaling calculations and adding 0 dimensioned summands
"""
# alcyon integration: the method (Makie plotting) is defined in ext/AlcyonGLMakieExt.jl and becomes
# available after `using GLMakie`.
function VisualizeDecomposition end

end
