# Package extension of alcyon, loaded when GLMakie is loaded next to alcyon (`using alcyon, GLMakie`).
#
# The GLMakie backend of alcyon.Visualization (packages/Visualization): it registers itself as
# the `:glmakie` backend, so that `alcyon.Visualization.visualize(x)` opens an interactive 2D /
# 3D figure of any drawable object (curves, points, rays, cones, polytopes, polyhedra, fans,
# Minkowski decompositions) instead of returning the drawing data. The methods it defines:
#   Visualization.makie_plot!(ax, d::Drawing; color)   a Drawing into an Axis / Axis3
#   Visualization.makie_figure(d::Drawing)             a figure with one axis
#   Visualization.makie_figure(dd::DecompositionDrawing)   the figure of VisualizeDecomposition
#
# Authors and origin: İsmail Tapan, MinkowskiDecomposition
# (https://gitlab.com/ismltpn/minkowski-decomposition, GPL-3.0, see
# packages/Geometry/MinkowskiDecomposition/LICENSE): the GLMakie part of
# `VisualizeDecomposition` (src/MinkowskiDecomposition.jl) -- the figure layout (the input
# polytope in the 3x3 block at the left, the summands in a grid of 3 rows, the sum of the
# summands at the right), `Axis` / `Axis3` by dimension, `mesh!` of `Polyhedra.Mesh(polytope)`
# for polytopes with more than two vertices, `lines!` for segments, `scatter!` for points --
# is kept in `makie_figure(::DecompositionDrawing)` and `makie_plot!`. It was moved here
# unchanged at the merge (alcyon does not depend on GLMakie) as the method of
# `VisualizeDecomposition`; consolidation step 5 (2026) made it the backend of
# alcyon.Visualization (the data preparation is packages/Visualization/
# minkowski_decomposition.jl, the deprecated VisualizeDecomposition forwards there).
# The interactive GUI script packages/Visualization/scripts/minkowski_decomposition_gui.jl
# (İsmail Tapan) uses this extension (it also needs LRSLib and GLPK).
#
# GLMakie is not installed on the test machine (too heavy): packages/Visualization/test
# checks that this file parses and only refers to names that exist in alcyon.Visualization.
module AlcyonGLMakieExt

using GLMakie
using Polyhedra
using alcyon.Visualization: Visualization, Drawing, DecompositionDrawing, register_backend!,
    bounds
using alcyon.Geometry: Geometry, backend, HVPolyhedron

# the axis of a drawing: Axis in the plane, Axis3 in space (İsmail Tapan)
_axis(fig, pos, d::Drawing) = d.dim == 3 ? Axis3(pos) : Axis(pos)

# a face as a triangle fan (the faces of a Drawing are convex polygons in cyclic order)
function _triangles(polygons)
    verts = Vector{Float64}[]
    faces = Tuple{Int,Int,Int}[]
    for (V, _) in polygons
        length(V) >= 3 || continue
        k = length(verts)
        append!(verts, V)
        for i in 2:length(V)-1
            push!(faces, (k + 1, k + i, k + i + 1))
        end
    end
    return verts, faces
end

"""
    makie_plot!(ax, d::Drawing; color = :red)

Plot the drawing into the axis: in space a 3D polytope that the drawing came from is meshed
with `Polyhedra.Mesh` (MinkowskiDecomposition's way; the Polyhedra.jl backend), other faces
as a triangle mesh; polygons of the plane with `poly!`; segments with `lines!`, points with
`scatter!` (red boxes for cusps and double points of curves, as in PTOPO).
"""
function Visualization.makie_plot!(ax, d::Drawing; color = :red)
    if !isempty(d.polygons)
        if d.dim == 3 && d.source isa HVPolyhedron && Geometry.dim(d.source) == 3
            GLMakie.mesh!(ax, Polyhedra.Mesh(backend(d.source)), color = color, shading = true)   # İsmail Tapan
        elseif d.dim == 3
            verts, faces = _triangles(d.polygons)
            isempty(faces) || GLMakie.mesh!(ax, reduce(hcat, verts)', reduce(hcat, collect.(faces))',
                                            color = color, shading = true)
        else
            for (V, _) in d.polygons
                GLMakie.poly!(ax, [Point2f(v...) for v in V], color = (color, 0.3), strokecolor = color, strokewidth = 1)
            end
        end
    end
    segcol = get(d.style, :segment_color, color)
    for (p, q) in d.segments
        GLMakie.lines!(ax, eachrow(hcat(p, q))..., color = segcol)      # İsmail Tapan
    end
    for (p, label) in d.points
        marker = label in ("b", "o", "v", "a", "e", "r", "i") ? :circle : :rect
        col = label in ("b", "o", "v", "a") ? :black : label == "e" ? :khaki : label == "r" ? :blue : :red
        GLMakie.scatter!(ax, p...; color = col, marker = marker, markersize = marker == :rect ? 10 : 7)
    end
    return ax
end

"""    makie_figure(d::Drawing)  a figure with the drawing in one axis"""
function Visualization.makie_figure(d::Drawing; color = :red)
    fig = Figure()
    ax = _axis(fig, fig[1, 1], d)
    isempty(d.title) || (ax.title = d.title)
    Visualization.makie_plot!(ax, d; color)
    return fig
end

"""
    makie_figure(dd::DecompositionDrawing)

The figure of MinkowskiDecomposition's VisualizeDecomposition (İsmail Tapan): the polytope in
the 3x3 block at the left, the summands in a grid of three rows, the sum of the summands at
the right.
"""
function Visualization.makie_figure(dd::DecompositionDrawing; color = :red)
    fig = Figure()
    ax = _axis(fig, fig[0:2, 0:2], dd.polytope)
    Visualization.makie_plot!(ax, dd.polytope; color)
    summandCount = length(dd.summands)
    for i = 1:summandCount
        figR = (i - 1) % 3
        figC = Int(floor((i - 1) / 3)) + 3
        ax = _axis(fig, fig[figR, figC], dd.summands[i])
        Visualization.makie_plot!(ax, dd.summands[i]; color)
    end
    endCol = Int(floor((max(summandCount, 1) - 1) / 3)) + 4
    ax = _axis(fig, fig[0:2, endCol:endCol+2], dd.sum)
    Visualization.makie_plot!(ax, dd.sum; color)
    return fig
end

function __init__()
    register_backend!(:glmakie, Visualization.makie_figure)
end

end # module AlcyonGLMakieExt
