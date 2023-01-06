module MinkowskiDecomposition

using CDDLib
using GLPK
using LRSLib
using QHull
using GLMakie
using LinearAlgebraX
using Polyhedra
include("MinkowskiDecompositionPolyhedra.jl")


function CalculateSummands(A::Matrix{Int}, b::Vector{<:Real}, lib::Polyhedra.Library=CDDLib.library(:exact))
    uab, summands = MinkowskiSummandsPolyhedra(A, b, lib)
    return summands
end

end