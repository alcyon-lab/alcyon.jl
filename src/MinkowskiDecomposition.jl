module MinkowskiDecomposition

using CDDLib
using GLMakie
using LinearAlgebraX
using Polyhedra
include("MinkowskiDecompositionPolyhedra.jl")

export CalculateSummands
export VisualizeDecomposition

function CalculateSummands(A::Matrix{Int}, b::Vector{<:Real}, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false)
    uab, summands = MinkowskiSummandsPolyhedra(A, b, lib, ignoreScaling=ignoreScaling)
    return summands
end

end