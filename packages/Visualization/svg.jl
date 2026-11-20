# The SVG writer of alcyon.Visualization: `svg` (the SVG document as a string) and `draw_svg`
# (written to a file), for plane drawings; no plotting dependency.
#
# Part of alcyon.Visualization (module file packages/Visualization/Visualization.jl).
# Authors and origin: the Julia port of PTOPO (Christina Katsamaki's PTOPO, Maple; port
# 2026-11-20): `draw_svg` of packages/Geometry/Curves/drawing.jl (moved here in consolidation
# step 5, git mv as curves.jl), "a minimal drawing without plotting dependencies" of the
# topology graph in the bounding box with the Maple colours (green segments; black, khaki,
# blue points; red boxes for cusps and double points). Generalized in step 5 to any `Drawing`
# (polygons with a palette, viewport from `bounds`) and to `DecompositionDrawing`s.

const POINT_COLORS = Dict("b" => "black", "o" => "black", "v" => "black", "a" => "black",
                          "e" => "khaki", "r" => "blue", "i" => "red")
_point_color(label) = get(POINT_COLORS, label, "red")      # "c", "d", "cd", ...: red box
_point_is_box(label) = !haskey(POINT_COLORS, label)
# the palette of the polygons (one colour per polygon)
const PALETTE = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2",
                 "#7f7f7f", "#bcbd22", "#17becf"]

"""
    svg(d::Drawing; size = 500, margin = 0.05) -> String
    svg(dd::DecompositionDrawing; size = 300) -> String

The SVG document of a plane drawing (`d.dim == 2`): the viewport is [`bounds`](@ref)`(d)`
scaled to fit `size` pixels (aspect ratio kept); polygons are filled with a palette (30 %
opacity), segments drawn in `d.style[:segment_color]` (black by default), points as circles
coloured by their label (red boxes for cusps and double points). A `DecompositionDrawing` is
laid out side by side: the polytope, the summands, their sum.
"""
function svg(d::Drawing; size::Integer = 500, margin::Real = 0.05)
    d.dim == 2 || throw(ArgumentError("SVG output is for plane drawings; this one is in R^3 (use `visualize` with GLMakie)"))
    io = IOBuffer()
    W, H = _svg_body!(io, d, Float64(size), margin, 0.0, 0.0)
    body = String(take!(io))
    return """<svg xmlns="http://www.w3.org/2000/svg" width="$(_fmt(W))" height="$(_fmt(H))" viewBox="0 0 $(_fmt(W)) $(_fmt(H))">\n""" *
           body * "</svg>\n"
end

_fmt(x::Real) = @sprintf("%.3f", x)

# the elements of d, placed at the offset (ox, oy); returns the width and height used
function _svg_body!(io::IO, d::Drawing, size::Float64, margin::Real, ox::Float64, oy::Float64)
    lo, hi = bounds(d; margin)
    w, h = hi[1] - lo[1], hi[2] - lo[2]
    s = size / max(w, h)
    W, H = w * s, h * s
    X(x) = ox + (x - lo[1]) * s
    Y(y) = oy + H - (y - lo[2]) * s
    isempty(d.title) || println(io, "<title>", _escape(d.title), "</title>")
    println(io, """<rect x="$(_fmt(ox))" y="$(_fmt(oy))" width="$(_fmt(W))" height="$(_fmt(H))" fill="white" stroke="black"/>""")
    for (i, (V, label)) in enumerate(d.polygons)
        col = PALETTE[mod1(i, length(PALETTE))]
        pts = join((_fmt(X(v[1])) * "," * _fmt(Y(v[2])) for v in V), " ")
        print(io, """<polygon points="$pts" fill="$col" fill-opacity="0.3" stroke="$col" stroke-width="1" """)
        isempty(label) || print(io, """data-label="$(_escape(label))" """)
        println(io, "/>")
    end
    segcol = string(get(d.style, :segment_color, "black"))
    for (p, q) in d.segments
        println(io, """<line x1="$(_fmt(X(p[1])))" y1="$(_fmt(Y(p[2])))" x2="$(_fmt(X(q[1])))" y2="$(_fmt(Y(q[2])))" stroke="$segcol" stroke-width="1.5"/>""")
    end
    for (p, label) in d.points
        if _point_is_box(label)
            println(io, """<rect x="$(_fmt(X(p[1]) - 3.5))" y="$(_fmt(Y(p[2]) - 3.5))" width="7" height="7" fill="red"/>""")
        else
            println(io, """<circle cx="$(_fmt(X(p[1])))" cy="$(_fmt(Y(p[2])))" r="3" fill="$(_point_color(label))"/>""")
        end
    end
    return W, H
end

_escape(s::AbstractString) = replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")

function svg(dd::DecompositionDrawing; size::Integer = 300, margin::Real = 0.05)
    dd.polytope.dim == 2 || throw(ArgumentError("SVG output is for plane drawings; this decomposition is in R^3 (use `visualize` with GLMakie)"))
    gap = 10.0
    io = IOBuffer()
    x = 0.0
    H = 0.0
    for d in (dd.polytope, dd.summands..., dd.sum)
        w, h = _svg_body!(io, d, Float64(size), margin, x, 0.0)
        x += w + gap
        H = max(H, h)
    end
    W = x - gap
    body = String(take!(io))
    return """<svg xmlns="http://www.w3.org/2000/svg" width="$(_fmt(W))" height="$(_fmt(H))" viewBox="0 0 $(_fmt(W)) $(_fmt(H))">\n""" *
           body * "</svg>\n"
end

"""    svg(x; size = 500, margin = 0.05, kw...)  the SVG of any drawable object (keywords to `drawing_data`)"""
svg(x; size::Integer = 500, margin::Real = 0.05, kw...) = svg(_drawing(x; kw...); size, margin)

"""
    draw_svg(x, filename; size = 500, kw...) -> filename

Write the SVG of `x` (a drawable object, a `Drawing` or a `DecompositionDrawing`; the keywords
go to `drawing_data`, e.g. `NN` for a curve, `box` for cones and fans) to `filename`. For a
parametric curve this is the "optional minimal drawing without plotting dependencies" of the
PTOPO port, in the bounding box of the curve with the Maple colours.
"""
function draw_svg(x, filename::AbstractString; size::Integer = 500, kw...)
    d = _drawing(x; kw...)
    write(filename, svg(d; size))
    return filename
end
