# The backend-agnostic drawing data of alcyon.Visualization: `Drawing`, `drawing_data`,
# `visualize` and the registry of plotting backends.
#
# Part of alcyon.Visualization (module file src/Visualization/Visualization.jl). Written
# for consolidation step 5 (2026). The design follows the PTOPO port's `draw`, which already
# returned the topology graph as data (points with labels and segments) instead of a plot
# (Christina Katsamaki's Maple `draw` returns a plot).

"""
    Drawing(dim; points = [], segments = [], polygons = [], box = nothing, title = "",
            style = Dict(), source = nothing)

Drawing data in `R^dim` (`dim` is 2 or 3), in `Float64` coordinates:

- `points`: a list of `(coordinates, label)`; the label is a short string that the backends
  map to a colour and marker with [`point_style`](@ref) (`"v"` vertex, `"o"` sample point,
  `"b"` boundary point, `"a"` apex, `"e"` extreme point, `"r"`, `"i"` isolated point: dots;
  `"c"`, `"d"` cusp, double point, also combinations like `"cd"`: red boxes);
- `segments`: a list of `(p, q)` coordinate pairs;
- `polygons`: a list of `(vertices, label)`, the vertices in cyclic order (a convex face in
  the plane or in space);
- `box`: the viewport `(lo, hi)` for the plane backends, or `nothing` (the bounding box of
  the data, see [`bounds`](@ref));
- `title`: shown by the backends; `style`: hints for the backends (`:segment_color`,
  `:fill_color`, ...); `source`: the object that was drawn (used by the GLMakie backend to
  mesh 3D polytopes through Polyhedra.jl).

Drawings of the same dimension can be merged with `merge` (or `+`).
"""
struct Drawing
    dim::Int
    points::Vector{Tuple{Vector{Float64},String}}
    segments::Vector{Tuple{Vector{Float64},Vector{Float64}}}
    polygons::Vector{Tuple{Vector{Vector{Float64}},String}}
    box::Union{Nothing,Tuple{Vector{Float64},Vector{Float64}}}
    title::String
    style::Dict{Symbol,Any}
    source::Any
end

function Drawing(dim::Integer; points = Tuple{Vector{Float64},String}[],
                 segments = Tuple{Vector{Float64},Vector{Float64}}[],
                 polygons = Tuple{Vector{Vector{Float64}},String}[],
                 box = nothing, title::AbstractString = "", style = Dict{Symbol,Any}(),
                 source = nothing)
    dim in (2, 3) || throw(ArgumentError("drawings live in the plane or in space (dim = $dim)"))
    pts = Tuple{Vector{Float64},String}[(_coords(p, dim), String(l)) for (p, l) in points]
    segs = Tuple{Vector{Float64},Vector{Float64}}[(_coords(p, dim), _coords(q, dim)) for (p, q) in segments]
    pols = Tuple{Vector{Vector{Float64}},String}[([_coords(v, dim) for v in V], String(l)) for (V, l) in polygons]
    b = box === nothing ? nothing : (_coords(box[1], dim), _coords(box[2], dim))
    return Drawing(dim, pts, segs, pols, b, String(title), Dict{Symbol,Any}(style), source)
end

function _coords(p, dim)
    length(p) == dim || throw(DimensionMismatch("a point of length $(length(p)) in a drawing of R^$dim"))
    return Vector{Float64}(Float64[_float(x) for x in p])
end
_float(x::Number) = Float64(x)
_float(x) = Float64(convert(Number, x))      # alcyon.Arithmetic.Symbolic with a numeric value

Base.:(==)(a::Drawing, b::Drawing) = a.dim == b.dim && a.points == b.points &&
    a.segments == b.segments && a.polygons == b.polygons && a.box == b.box

# The meaning of a point label, one table for all backends (concept-placement pass, 2026: it
# was `POINT_COLORS` of svg.jl, Christina Katsamaki's PTOPO colours, and a hand-written copy in
# ext/AlcyonGLMakieExt.jl).
const POINT_STYLES = Dict{String,Tuple{String,Symbol}}(
    "v" => ("black", :circle),   # vertex
    "o" => ("black", :circle),   # sample point (curves)
    "b" => ("black", :circle),   # boundary point (curves)
    "a" => ("black", :circle),   # apex
    "e" => ("khaki", :circle),   # extreme point (curves)
    "r" => ("blue", :circle),
    "i" => ("red", :circle),     # isolated point (curves)
)
const DEFAULT_POINT_STYLE = ("red", :rect)   # "c", "d", "cd" (cusp, double point) and any other label

"""
    point_style(label) -> (colour, marker)

How the backends draw a point of a [`Drawing`](@ref) with the given label: the colour name
(`"black"`, `"khaki"`, `"blue"`, `"red"`) and the marker (`:circle`, or `:rect` for a box).
`"v"`, `"o"`, `"b"`, `"a"` are black dots, `"e"` a khaki dot, `"r"` a blue dot, `"i"` a red dot;
every other label (`"c"`, `"d"`, `"cd"`: cusps and double points of curves) is a red box.
"""
point_style(label::AbstractString) = get(POINT_STYLES, label, DEFAULT_POINT_STYLE)

"""
    merge(d1::Drawing, d2::Drawing...)   (also d1 + d2)

The drawings together (same dimension); the box is the union of the given boxes.
"""
function Base.merge(d::Drawing, ds::Drawing...)
    all(e -> e.dim == d.dim, ds) || throw(DimensionMismatch("drawings of different dimensions"))
    boxes = [e.box for e in (d, ds...) if e.box !== nothing]
    box = isempty(boxes) ? nothing :
          (reduce((a, b) -> min.(a, b), first.(boxes)), reduce((a, b) -> max.(a, b), last.(boxes)))
    return Drawing(d.dim, vcat(d.points, (e.points for e in ds)...),
                   vcat(d.segments, (e.segments for e in ds)...),
                   vcat(d.polygons, (e.polygons for e in ds)...), box, d.title,
                   merge(d.style, (e.style for e in ds)...), d.source)
end
Base.:+(d1::Drawing, d2::Drawing) = merge(d1, d2)

"""
    bounds(d::Drawing; margin = 0.05) -> (lo, hi)

The viewport of the drawing: its `box` if it has one, else the bounding box of all its
coordinates, enlarged by `margin` (a fraction of the extent) on every side; degenerate
directions get an extent of 1.
"""
function bounds(d::Drawing; margin::Real = 0.05)
    d.box === nothing || return d.box
    cs = _all_coordinates(d)
    isempty(cs) && return (fill(-1.0, d.dim), fill(1.0, d.dim))
    lo = copy(reduce((a, b) -> min.(a, b), cs))     # (copies: a single point is its own min and max)
    hi = copy(reduce((a, b) -> max.(a, b), cs))
    for i in 1:d.dim
        if hi[i] - lo[i] < 1e-12
            lo[i] -= 0.5; hi[i] += 0.5
        end
    end
    ext = hi .- lo
    return (lo .- margin .* ext, hi .+ margin .* ext)
end

function _all_coordinates(d::Drawing)
    cs = Vector{Float64}[]
    for (p, _) in d.points; push!(cs, p); end
    for (p, q) in d.segments; push!(cs, p); push!(cs, q); end
    for (V, _) in d.polygons; append!(cs, V); end
    return cs
end

Base.isempty(d::Drawing) = isempty(d.points) && isempty(d.segments) && isempty(d.polygons)

function Base.show(io::IO, d::Drawing)
    print(io, "Drawing in R^", d.dim, " (", length(d.points), " points, ", length(d.segments),
          " segments, ", length(d.polygons), " polygons", isempty(d.title) ? "" : ", \"" * d.title * "\"", ")")
end

# ---------------------------------------------------------------------------------------------
# drawing_data

"""
    drawing_data(x; kw...) -> Drawing

The drawing data of an object of alcyon (see the methods: curves, points, rays, cones,
polytopes, polyhedra, fans). A `Drawing` is returned unchanged.
"""
drawing_data(d::Drawing; kw...) = d

# ---------------------------------------------------------------------------------------------
# backends and visualize

"""
    register_backend!(name::Symbol, plot)

Register a plotting backend: `plot(d)` renders a `Drawing` (or a `DecompositionDrawing`) and
returns the figure. Package extensions call this when they are loaded (`AlcyonGLMakieExt`
registers `:glmakie`). `backends()` lists the registered names.
"""
register_backend!(name::Symbol, plot) = (BACKENDS[name] = plot; name)
const BACKENDS = Dict{Symbol,Any}()
"""    backends() -> Vector{Symbol}   the registered plotting backends (e.g. `[:glmakie]` after `using GLMakie`)"""
backends() = sort!(collect(keys(BACKENDS)))

"""
    visualize(x; backend = nothing, kw...)

Visualize `x` (any drawable object, a `Drawing` or a `DecompositionDrawing`): with a plotting
backend loaded (`using GLMakie` next to alcyon, or the `backend` keyword naming a registered
backend), the figure of the backend is returned (and displayed by the REPL); without one, the
drawing data is returned (`drawing_data(x; kw...)`), which [`svg`](@ref) / [`draw_svg`](@ref)
can still write for plane drawings. The keywords go to `drawing_data` (e.g. `box` for cones
and fans, `NN` for curves).
"""
function visualize(x; backend::Union{Nothing,Symbol} = nothing, kw...)
    d = _drawing(x; kw...)
    name = backend === nothing ? _default_backend() : backend
    name === nothing && return d
    haskey(BACKENDS, name) || throw(ArgumentError(
        "no visualization backend $name is loaded (registered: $(backends()); `using GLMakie` loads :glmakie)"))
    return BACKENDS[name](d)
end
_drawing(x; kw...) = drawing_data(x; kw...)
_default_backend() = isempty(BACKENDS) ? nothing : first(backends())

# ---------------------------------------------------------------------------------------------
# the hooks of the GLMakie backend (ext/AlcyonGLMakieExt.jl adds the methods)

"""
    makie_plot!(ax, d::Drawing; color = :red)

Plot a drawing into a Makie axis (`Axis` for the plane, `Axis3` for space): polygons /
faces as meshes, segments as lines, points as scatter. Defined by the package extension
AlcyonGLMakieExt (`using GLMakie`); `makie_figure(d)` / `makie_figure(dd)` build whole figures
(a `DecompositionDrawing` in the layout of MinkowskiDecomposition's VisualizeDecomposition:
the polytope at the left, the summands in a grid, their sum at the right), and are what
[`visualize`](@ref) calls through the `:glmakie` backend.
"""
function makie_plot! end
"""    makie_figure(d)  the GLMakie figure of a Drawing / DecompositionDrawing (extension AlcyonGLMakieExt)"""
function makie_figure end
