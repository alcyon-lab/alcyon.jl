# Package extension of alcyon, loaded when GLMakie is loaded next to alcyon (`using alcyon, GLMakie`).
#
# Holds the GLMakie-dependent part of the Minkowski decomposition of alcyon.Geometry
# (MinkowskiDecomposition, İsmail Tapan, https://gitlab.com/ismltpn/minkowski-decomposition,
# GPL-3.0): the method of `VisualizeDecomposition`, moved here unchanged from
# MinkowskiDecomposition's src/MinkowskiDecomposition.jl so that alcyon itself does not depend
# on GLMakie. The docstring stays with the function stub in
# packages/Geometry/minkowski_decomposition.jl (consolidation step 3: the code of
# MinkowskiDecomposition is part of alcyon.Geometry; alcyon.Geometry.MinkowskiDecomposition is
# a deprecated alias module that re-exports the same function).
# The interactive GUI script packages/Geometry/scripts/minkowski_decomposition_gui.jl is not
# part of this extension (it is a standalone script that also needs LRSLib and GLPK).
module AlcyonGLMakieExt

using GLMakie
using Polyhedra
using alcyon.Geometry: Geometry, BuildPolyhedraPolytope, CalculateSummands,
    CalculateSumOfSummands, DefaultLib

function Geometry.VisualizeDecomposition(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false)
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

end # module AlcyonGLMakieExt
