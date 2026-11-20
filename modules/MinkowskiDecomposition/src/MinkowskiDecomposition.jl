module MinkowskiDecomposition


using CDDLib
using GLMakie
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
function VisualizeDecomposition(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false)
    @assert(size(A, 2) <= 3)
    is3d = size(A, 2) == 3
    poly = BuildPolyhedraPolytope(A, b, lib)
    summands = CalculateSummands(A, b, lib, ignoreScaling=ignoreScaling)
    fig = Figure()
    summandCount = size(summands, 1)
    if is3d
        ax = Axis3(fig[0:2, 0:2])
    else
        ax = Axis(fig[0:2, 0:2])
    end
    GLMakie.mesh!(ax, Polyhedra.Mesh(poly), color=:red, shading=true)
    for i = 1:summandCount
        summand = summands[i]
        figR = (i - 1) % 3
        figC = Int(floor((i - 1) / 3)) + 3
        if is3d
            ax = Axis3(fig[figR, figC])
        else
            ax = Axis(fig[figR, figC])
        end
        vertices = collect(Polyhedra.points(summand))
        if size(vertices, 1) > 2
            GLMakie.mesh!(ax, Polyhedra.Mesh(summand), color=:red, shading=true)
        elseif size(vertices, 1) == 2
            GLMakie.lines!(ax, eachrow(hcat(vertices...))..., color=:red)
        elseif size(vertices, 1) == 1
            GLMakie.scatter!(ax, eachrow(hcat(vertices...))..., color=:red)
        end
    end
    endCol = Int(floor((summandCount - 1) / 3)) + 4
    if is3d
        ax = Axis3(fig[0:2, endCol:endCol+2])
    else
        ax = Axis(fig[0:2, endCol:endCol+2])
    end
    GLMakie.mesh!(ax, Polyhedra.Mesh(CalculateSumOfSummands(summands, lib)), color=:red, shading=true)
    fig
end

end
