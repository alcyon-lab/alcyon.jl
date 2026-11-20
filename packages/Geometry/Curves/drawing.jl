# Drawing of the topology graph of a parametric plane curve: draw (data), draw_svg (SVG file).
#
# MOVES TO alcyon.Visualization IN CONSOLIDATION STEP 5 (all visualization goes there); it is a
# separate file of alcyon.Geometry.Curves until then.
#
# Authors and origin: Christina Katsamaki, PTOPO (Maple; `draw`, which returns a Maple plot),
# https://github.com/zafeirakopoulos/PTOPO; the Julia port (2026-11-20), where `draw` returns
# data and `draw_svg` writes a simple SVG with the Maple colours. Moved unchanged from
# packages/Geometry/ptopo.jl (consolidation step 4).

_par(t::RootOf) = get_midpoint(t)
_par(t) = QQ(t)
_label(t::RootOf) = t.other
_label(t) = "o"

get_points(L, R, d) = d == 0 ? Any[L, R] : Any[L, compute_rational_in_between(L, R, d)..., R]

"""
    draw(c; NN = 2) -> (points, segments)

The graph of the topology as data (the Maple version returns a plot):
`points` is a list of `(coords, label)` with label "b"/"o" (boundary or sample
point, black), "e" (extreme, khaki), "i" (isolated, red asterisk) or a
combination of "c"/"d" (cusp/double point, red box); `segments` is a list of
coordinate pairs.  Coordinates are `Float64`, computed exactly at the rational
parameters or at the midpoints of the isolating intervals.
"""
function draw(c::Curve; NN::Integer = 2)
    isempty(c.Tt) && topology(c)
    pts = Tuple{Vector{Float64},String}[]
    segs = Tuple{Vector{Float64},Vector{Float64}}[]
    co(t) = Float64.(_phi_at(c, _par(t)))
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
    (points = pts, segments = segs)
end
draw(p::AbstractVector, q::AbstractVector; NN::Integer = 3, kw...) = draw(topology(p, q; kw...); NN)

"""
    draw_svg(c, filename; NN = 2, size = 500)

Optional minimal drawing without plotting dependencies: writes the graph of
[`draw`](@ref) as an SVG file (Maple colours), in the bounding box.
"""
function draw_svg(c::Curve, filename::AbstractString; NN::Integer = 2, size::Integer = 500)
    g = draw(c; NN)
    b = c.box
    l, r, bo, to = Float64(b.left), Float64(b.right), Float64(b.bottom), Float64(b.top)
    X(x) = (x - l) / (r - l) * size
    Y(y) = size - (y - bo) / (to - bo) * size
    col(lbl) = lbl in ("b", "o") ? "black" : lbl == "e" ? "khaki" : lbl == "r" ? "blue" : "red"
    open(filename, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$size" height="$size" viewBox="0 0 $size $size">""")
        println(io, """<rect x="0" y="0" width="$size" height="$size" fill="white" stroke="black"/>""")
        for (p, q) in g.segments
            @printf(io, "<line x1=\"%.3f\" y1=\"%.3f\" x2=\"%.3f\" y2=\"%.3f\" stroke=\"green\" stroke-width=\"1.5\"/>\n",
                    X(p[1]), Y(p[2]), X(q[1]), Y(q[2]))
        end
        for (p, lbl) in g.points
            if lbl in ("b", "o", "e", "r")
                @printf(io, "<circle cx=\"%.3f\" cy=\"%.3f\" r=\"3\" fill=\"%s\"/>\n", X(p[1]), Y(p[2]), col(lbl))
            else
                @printf(io, "<rect x=\"%.3f\" y=\"%.3f\" width=\"7\" height=\"7\" fill=\"red\"/>\n", X(p[1]) - 3.5, Y(p[2]) - 3.5)
            end
        end
        println(io, "</svg>")
    end
    filename
end
