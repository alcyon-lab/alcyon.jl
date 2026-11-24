# Drawing data of the polyhedral objects of alcyon.Geometry: points and vertices, rays,
# polyhedral cones (clipped to a box), polytopes and polyhedra (polygons in the plane, faces in
# space), polyhedral fans.
#
# Part of alcyon.Visualization (module file src/Visualization/Visualization.jl). Written
# for consolidation step 5 (2026). The faces come from alcyon.Geometry's `faces` (the
# vertex-facet incidences of the Polyhedra.jl backend, polytopes.jl); the clipping of cones
# and unbounded polyhedra is the intersection with a box polytope (alcyon.Geometry's `box`)
# through the same backend.
# The idea of drawing a polytope by its vertices (point / segment / mesh by their number) is
# İsmail Tapan's, from VisualizeDecomposition (MinkowskiDecomposition).

# ---------------------------------------------------------------------------------------------
# boxes: `box` is nothing (default), a number b ([-b, b]^n), or a pair (lo, hi) of vectors

function _box(box, n::Int, default)
    box === nothing && return default
    if box isa Real
        box > 0 || throw(ArgumentError("the half-width of the box must be positive"))
        return (fill(-Float64(box), n), fill(Float64(box), n))
    end
    lo, hi = Float64.(collect(box[1])), Float64.(collect(box[2]))
    (length(lo) == n && length(hi) == n) || throw(DimensionMismatch("a box of R^$n needs two vectors of length $n"))
    all(lo .< hi) || throw(ArgumentError("the box must have lo < hi in every coordinate"))
    return (lo, hi)
end

# P clipped to the box (lo, hi) (Float64 corners, converted to the coefficient type of P). The
# box polytope is alcyon.Geometry's `box` (this file's `_box_polytope` until the
# concept-placement pass).
function _clip(P::Union{Polyhedron,Polytope}, (lo, hi))
    T = eltype(P)
    conv(x) = T <: AbstractFloat ? T(x) : T(rationalize(BigInt, x))
    return Polytope(P ∩ Geometry.box(conv.(lo), conv.(hi); lib = Geometry.library(P)))
end

# ---------------------------------------------------------------------------------------------
# polygons: the vertices of a convex face in cyclic order (sorted by angle around the centroid
# in the plane of the face)

function _cyclic(V::Vector{Vector{Float64}})
    length(V) <= 3 && return V
    c = sum(V) ./ length(V)
    u = V[1] .- c
    nu = LinearAlgebra.norm(u)
    nu < 1e-14 && return V
    u ./= nu
    v = nothing
    for k in 2:length(V)
        w = V[k] .- c
        w = w .- LinearAlgebra.dot(w, u) .* u
        if LinearAlgebra.norm(w) > 1e-10 * max(1.0, LinearAlgebra.norm(V[k]))
            v = w ./ LinearAlgebra.norm(w)
            break
        end
    end
    v === nothing && return V                 # collinear
    angle(x) = atan(LinearAlgebra.dot(x .- c, v), LinearAlgebra.dot(x .- c, u))
    return V[sortperm(angle.(V))]
end

_f64(v) = Vector{Float64}(Float64[_float(x) for x in v])

# a segment with its endpoints in lexicographic order (so that duplicates are found)
_canon(s::Tuple) = s[1] <= s[2] ? (s[1], s[2]) : (s[2], s[1])

# ---------------------------------------------------------------------------------------------
# points

"""
    drawing_data(p::AbstractVector{<:Number}; label = "v")
    drawing_data(p::Point), drawing_data(v::Vertex)   (any AbstractPoint)
    drawing_data(points::AbstractVector{<:AbstractVector{<:Number}}; label = "v")

A point, or a list of points, as drawing data (label `"v"`, a black dot).
"""
function drawing_data(p::AbstractVector{<:Number}; label::AbstractString = "v")
    return Drawing(length(p); points = [(p, label)], title = "point")
end
drawing_data(p::AbstractPoint; kw...) = drawing_data(vec(p.coordinates); kw...)   # Point, Vertex
function drawing_data(ps::AbstractVector{<:AbstractVector{<:Number}}; label::AbstractString = "v")
    isempty(ps) && throw(ArgumentError("no points to draw"))
    return Drawing(length(first(ps)); points = [(p, label) for p in ps], title = "points")
end

"""
    drawing_data(objects::AbstractVector; kw...)

A list of drawable objects (rays, cones, polytopes, ...) drawn together (`merge`).
"""
function drawing_data(xs::AbstractVector; kw...)
    isempty(xs) && throw(ArgumentError("nothing to draw"))
    return merge((drawing_data(x; kw...) for x in xs)...)
end

# ---------------------------------------------------------------------------------------------
# rays

# the parameter t at which apex + t direction leaves the box (Inf if it never does)
function _exit(apex, dir, lo, hi)
    t = Inf
    for i in eachindex(dir)
        if dir[i] > 0
            t = min(t, (hi[i] - apex[i]) / dir[i])
        elseif dir[i] < 0
            t = min(t, (lo[i] - apex[i]) / dir[i])
        end
    end
    return t
end

"""
    drawing_data(r::Ray; box = nothing)
    drawing_data(rays::AbstractVector{<:Ray}; box = nothing)

A ray as the segment from its apex (label `"a"`) along its direction: to `apex + direction`
without a box, to the boundary of the box otherwise (`box`: a number `b` for `[-b, b]^n` or
a pair `(lo, hi)`).
"""
function drawing_data(r::Ray; box = nothing)
    apex, dir = _f64(r.apex), _f64(r.direction)
    n = length(apex)
    if box === nothing
        q = apex .+ dir
    else
        lo, hi = _box(box, n, nothing)
        t = _exit(apex, dir, lo, hi)
        q = isfinite(t) && t > 0 ? apex .+ t .* dir : apex
    end
    segs = q == apex ? Tuple{Vector{Float64},Vector{Float64}}[] : [(apex, q)]
    return Drawing(n; points = [(apex, "a")], segments = segs, title = "ray")
end

# ---------------------------------------------------------------------------------------------
# polytopes and polyhedra

_default_box(P::Union{Polyhedron,Polytope}) = (V = vertices(P); n = ambient_dimension(P);
    isempty(V) ? (fill(-1.0, n), fill(1.0, n)) :
    (_f64(reduce((a, b) -> min.(a, b), V)) .- 1, _f64(reduce((a, b) -> max.(a, b), V)) .+ 1))

"""
    drawing_data(P::Polytope; label = "")
    drawing_data(P::Polyhedron; box = nothing, label = "")

A polytope in the plane or in space: its vertices (label `"v"`), its edges as segments, and
its polygon (in the plane) or its facets as polygons (in space, the vertices of each facet in
cyclic order). Lower-dimensional polytopes give a segment or a point. An unbounded polyhedron
is clipped to the `box` (default: the bounding box of its vertices enlarged by 1) first.
"""
function drawing_data(P::Union{Polyhedron,Polytope}; box = nothing, label::AbstractString = "")
    n = ambient_dimension(P)
    n in (2, 3) || throw(ArgumentError("only polyhedra of the plane and of space are drawn (this one is in R^$n)"))
    Q = isbounded(P) ? Polytope(P) : _clip(P, _box(box, n, _default_box(P)))
    V = [_f64(v) for v in vertices(Q)]
    d = dim(Q)
    pts = [(v, "v") for v in V]
    segs = Tuple{Vector{Float64},Vector{Float64}}[]
    pols = Tuple{Vector{Vector{Float64}},String}[]
    if d == 1
        push!(segs, (V[1], V[2]))
    elseif d >= 2
        for E in faces(Q, 1)
            VE = vertices(E)
            push!(segs, (_f64(VE[1]), _f64(VE[2])))
        end
        if d == 2
            push!(pols, (_cyclic(V), label))
        else
            for F in faces(Q, 2)
                push!(pols, (_cyclic([_f64(v) for v in vertices(F)]), label))
            end
        end
    end
    return Drawing(n; points = pts, segments = segs, polygons = pols,
                   title = isbounded(P) ? "polytope" : "polyhedron (clipped)", source = P)
end

# ---------------------------------------------------------------------------------------------
# cones and fans

"""
    drawing_data(cone::PolyhedralCone; box = nothing, label = "")

A polyhedral cone clipped to the `box` (a number `b` for `[-b, b]^n`, a pair `(lo, hi)`;
default `apex ± 1`): the clipped cone as a polygon (plane) or faces (space), its rays as
segments from the apex (label `"a"`) to the boundary of the box, and the vertices of the
clipped cone. The openness flags and the sign of the cone are not drawn.
"""
function drawing_data(cone::PolyhedralCone; box = nothing, label::AbstractString = "")
    n = ambient_dimension(cone)
    n in (2, 3) || throw(ArgumentError("only cones of the plane and of space are drawn (this one is in R^$n)"))
    apex = _f64(cone.apex)
    lo, hi = _box(box, n, (apex .- 1, apex .+ 1))
    d = isempty(cone.rays) ? Drawing(n; points = [(apex, "a")]) :
        drawing_data(_clip(Polyhedron(cone), (lo, hi)); label)
    segs = [_canon(s) for s in d.segments]
    for r in cone.rays
        dir = _f64(r.direction)
        t = _exit(apex, dir, lo, hi)
        isfinite(t) && t > 0 && push!(segs, _canon((apex, apex .+ t .* dir)))
    end
    pts = vcat([(apex, "a")], [p for p in d.points if p[1] != apex])
    return Drawing(n; points = pts, segments = unique(segs), polygons = d.polygons,
                   box = (lo, hi), title = "cone (clipped)", source = cone)
end

"""
    drawing_data(F::PolyhedralFan; box = 1)

A polyhedral fan: each maximal cone clipped to the `box` (default `[-1, 1]^n`), as polygons
labelled `"cone i"`, with the rays as segments.
"""
function drawing_data(F::PolyhedralFan; box = 1)
    n = ambient_dimension(F)
    n == 0 && return Drawing(2; title = "fan", source = F)        # the empty fan (R^0)
    n in (2, 3) || throw(ArgumentError("only fans of the plane and of space are drawn (this one is in R^$n)"))
    lo, hi = _box(box, n, nothing)
    ds = [drawing_data(c; box = (lo, hi), label = "cone $i") for (i, c) in enumerate(maximal_cones(F))]
    isempty(ds) && return Drawing(n; box = (lo, hi), title = "fan", source = F)
    d = merge(ds...)
    return Drawing(n; points = unique(d.points), segments = unique(d.segments),
                   polygons = d.polygons, box = (lo, hi), title = "fan", source = F)
end
