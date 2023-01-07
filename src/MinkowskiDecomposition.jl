module MinkowskiDecomposition

using CDDLib
using GLPK
using LRSLib
using QHull
using GLMakie
using LinearAlgebraX
using Polyhedra
include("MinkowskiDecompositionPolyhedra.jl")

export CalculateSummands

function CalculateSummands(A::Matrix{Int}, b::Vector{<:Real}, lib::Polyhedra.Library=DefaultLib)
    uab, summands = MinkowskiSummandsPolyhedra(A, b, lib)
    return summands
end

end