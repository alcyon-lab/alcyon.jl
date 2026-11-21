# Drawing of the topology graph of a parametric plane curve: `draw` (the graph as a Drawing),
# `drawing_data(::Curve)`.
#
# Part of alcyon.Visualization (module file packages/Visualization/Visualization.jl).
# Authors and origin: Christina Katsamaki, PTOPO (Maple; `draw`, which returns a Maple plot),
# https://github.com/zafeirakopoulos/PTOPO; the Julia port (2026-11-20), where `draw` returns
# data. Moved unchanged from packages/Geometry/ptopo.jl (consolidation step 4) to
# packages/Geometry/Curves/drawing.jl, and from there to this file in consolidation step 5
# (git mv); `draw` now returns a `Drawing` (same points and segments) and `draw_svg` is the
# generic SVG writer of svg.jl (the Maple colours are kept there). The curve itself is
# alcyon.Geometry.Curves.Curve (packages/Geometry/Curves/ParametricCurves.jl); the points are
# `Curves.point_at` (concept-placement pass; the helpers `_par` and the private `_phi_at` before).

_label(t::RootOf) = t.other
_label(t) = "o"

get_points(L, R, d) = d == 0 ? Any[L, R] : Any[L, compute_rational_in_between(L, R, d)..., R]

"""
    draw(c::Curve; NN = 2) -> Drawing

The graph of the topology of the plane parametric curve `c` as drawing data (the Maple
version returns a plot): `points` is a list of `(coords, label)` with label "b"/"o" (boundary
or sample point), "e" (extreme), "i" (isolated) or a combination of "c"/"d" (cusp/double
point), drawn as [`point_style`](@ref) says (black, khaki, red dots; red boxes); `segments`
is a list of coordinate pairs. The coordinates are `Float64`, computed exactly at the rational parameters or at the midpoints of
the isolating intervals, refined to width 1e-30 (`Curves.point_at`); `NN` sample points are inserted between consecutive points of
interest. The viewport is the bounding box of the curve (`c.box`); the topology is computed
first if it is not yet.
"""
function draw(c::Curve; NN::Integer = 2)
    isempty(c.Tt) && topology(c)
    pts = Tuple{Vector{Float64},String}[]
    segs = Tuple{Vector{Float64},Vector{Float64}}[]
    co(t) = Float64.(point_at(c, t))   # at a RootOf: refined, then at the midpoint (Curves.point_at)
    seg!(a, b) = push!(segs, (co(a), co(b)))
    pt!(a) = push!(pts, (co(a), _label(a)))
    for L in c.Sq
        for i in 1:length(L)-1
            (L[i].other == "b" && L[i+1].other == "b") && continue
            points = get_points(L[i], L[i+1], NN)
            for j in 1:length(points)-1
                seg!(points[j], points[j+1]); pt!(points[j]); pt!(points[j+1])
            end
        end
        # We might need to connect the first and the last point
        if L[1].other != "b" || L[end].other != "b"
            lst1 = [L[1].J[1] - i for i in 1:NN]
            seg!(L[1], lst1[1])
            foreach(i -> seg!(lst1[i], lst1[i+1]), 1:NN-1)
            foreach(pt!, lst1)
            lst2 = [L[end].J[2] + i for i in 1:NN]
            seg!(L[end], lst2[1])
            foreach(i -> seg!(lst2[i], lst2[i+1]), 1:NN-1)
            foreach(pt!, lst2)
            seg!(lst1[NN], lst2[NN])
        end
    end
    foreach(p -> push!(pts, (p, "i")), c.IP_lst)
    b = c.box
    box = b === nothing ? nothing :
          (Float64[b.left, b.bottom], Float64[b.right, b.top])
    return Drawing(2; points = pts, segments = segs, box, title = "parametric curve",
                   style = Dict{Symbol,Any}(:segment_color => "green"), source = c)
end
draw(p::AbstractVector, q::AbstractVector; NN::Integer = 3, kw...) = draw(topology(p, q; kw...); NN)

"""    drawing_data(c::Curve; NN = 2)  the topology graph of the curve, see [`draw`](@ref)"""
drawing_data(c::Curve; NN::Integer = 2) = draw(c; NN)
