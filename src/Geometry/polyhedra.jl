# Polyhedra: alcyon's Polyhedron type and the operations shared with Polytope (polytopes.jl).
#
# Part of alcyon.Geometry (module file src/Geometry/Geometry.jl). Authors and origin:
#  - Zafeirakis Zafeirakopoulos (alcyon, 2021; PO restructuring 2023): src/Geometry/
#    Polyhedron.jl (this file is that one, moved with git mv), the `Polyhedron` skeleton with
#    the fields vertices, rays, lines, inequalities, equations; and the AbstractPolyhedron
#    hierarchy (AbstractPolyhedron.jl, since consolidation step 5 abstract_polyhedra.jl).
#  - Consolidation step 3 (2026): the content. Decision of Zafeirakis Zafeirakopoulos: "own
#    types, Polyhedra.jl backend": the types store the H/V data, conversions, faces and
#    Minkowski sums are delegated to Polyhedra.jl + CDDLib (see polyhedra_backend.jl).
#  - General versions of the helpers of MinkowskiDecomposition (İsmail Tapan, src/Helpers.jl):
#    `facets` (GetFacetsOfCone), `issubset` (IsInsideAnotherCone), `==` (CompareCones).
#
# Conventions.
#   H-representation: { x ∈ R^n : A x ≤ b, C x = d }   (`inequalities(P) = (A, b)`,
#                                                         `equations(P) = (C, d)`)
#   V-representation: conv(vertices) + cone(rays) + span(lines)
# (Polyhedra.jl's conventions; alcyon's PolyhedralCone uses A x ≥ b, see cones.jl.)
# Either representation may be missing (`nothing`); it is computed from the other one on first
# use, through the backend library `lib`, and cached. Computed representations are
# irredundant; a representation given by the user is kept as given until `facets` or
# `vertices` need the irredundant one.

export AbstractPolytope, Polyhedron, Polytope, backend, library,
    vertices, rays, lines, inequalities, equations, vrepresentation,
    ambient_dimension, dim, isbounded, ispointed, facets, nfacets, faces, f_vector,
    translate, box

"""
    AbstractPolytope <: AbstractPolyhedron

Bounded polyhedra. (In alcyon.Polyhedra since 2021, Zafeirakis Zafeirakopoulos; consolidation
step 3: a subtype of AbstractPolyhedron.)
"""
abstract type AbstractPolytope <: AbstractPolyhedron end

"""
    Polyhedron(A, b; equations = nothing, lib = DefaultLib)       # H: {x : A x ≤ b, C x = d}
    Polyhedron(vertices; rays = [], lines = [], lib = DefaultLib)  # V: conv + cone + span
    Polyhedron(p::Polyhedra.Polyhedron)                             # from Polyhedra.jl
    Polyhedron(cone::PolyhedralCone)                                # the (closed) cone
    Polyhedron(P::Polytope)

A convex polyhedron in R^n, stored by its H- and/or V-representation with coefficients of
type `T` (`Rational{BigInt}` for integer / rational data, `Float64` for floating-point data).
`equations = (C, d)` adds the equations `C x = d`. The missing representation is computed
lazily with the Polyhedra.jl library `lib` (exact cdd by default; e.g. `CDDLib.Library(:float)`
or `LRSLib.Library()` can be given instead) and cached, as is the Polyhedra.jl object
(`backend(P)`).

Fields (all but `n` and `lib` are caches, `nothing` until known): `vertices`, `rays`, `lines`
(vectors of `Vector{T}`), `inequalities = (A, b)`, `equations = (C, d)`. Use the accessor
functions of the same names.

The type is the skeleton of Zafeirakis Zafeirakopoulos (2021) filled in consolidation step 3.
"""
mutable struct Polyhedron{T<:Real} <: AbstractPolyhedron
    n::Int                                                   # ambient dimension
    vertices::Union{Vector{Vector{T}},Nothing}
    rays::Union{Vector{Vector{T}},Nothing}
    lines::Union{Vector{Vector{T}},Nothing}
    inequalities::Union{Tuple{Matrix{T},Vector{T}},Nothing}   # A x ≤ b
    equations::Union{Tuple{Matrix{T},Vector{T}},Nothing}      # C x = d
    lib::Polyhedra.Library
    backend::Union{Polyhedra.Polyhedron,Nothing}
    hirredundant::Bool
    virredundant::Bool
end

"""
    Polytope(A, b; equations = nothing, lib = DefaultLib, check = true)   # bounded H-polyhedron
    Polytope(vertices; lib = DefaultLib)                                  # convex hull
    Polytope(p::Polyhedra.Polyhedron), Polytope(P::Polyhedron)

A convex polytope (a bounded `Polyhedron`), with the same representation, caches and
functions as [`Polyhedron`](@ref); its `rays` and `lines` are empty. Built from an
H-representation, boundedness is checked (`check = true`, which computes the vertices).
Polytopes have `faces`, `f_vector`, `normal_fan` and the Minkowski decomposition
(`minkowski_decomposition`, `indecomposable_summands`).

The type is the skeleton of Zafeirakis Zafeirakopoulos (2021) filled in consolidation step 3.
"""
mutable struct Polytope{T<:Real} <: AbstractPolytope
    n::Int
    vertices::Union{Vector{Vector{T}},Nothing}
    rays::Union{Vector{Vector{T}},Nothing}
    lines::Union{Vector{Vector{T}},Nothing}
    inequalities::Union{Tuple{Matrix{T},Vector{T}},Nothing}
    equations::Union{Tuple{Matrix{T},Vector{T}},Nothing}
    lib::Polyhedra.Library
    backend::Union{Polyhedra.Polyhedron,Nothing}
    hirredundant::Bool
    virredundant::Bool
end

# the code below works on both types

Base.eltype(::Union{Polyhedron{T},Polytope{T}}) where {T} = T

# ---------------------------------------------------------------------------------------------
# construction

function _from_h(::Type{P}, A::AbstractMatrix, b::AbstractVector, equations, lib) where {P}
    C, d = equations === nothing ? (zeros(Int, 0, size(A, 2)), Int[]) : equations
    n = size(A, 2)
    size(A, 1) == length(b) || throw(DimensionMismatch("A has $(size(A, 1)) rows but b has $(length(b)) entries"))
    size(C, 1) == length(d) || throw(DimensionMismatch("C has $(size(C, 1)) rows but d has $(length(d)) entries"))
    (size(C, 2) == n || size(C, 1) == 0) || throw(DimensionMismatch("A and C have different numbers of columns"))
    T = _coefftype(A, b, C, d)
    C = size(C, 1) == 0 ? zeros(T, 0, n) : C
    return P{T}(n, nothing, nothing, nothing, (Matrix{T}(A), Vector{T}(b)), (Matrix{T}(C), Vector{T}(d)),
                lib, nothing, false, false)
end

function _from_v(::Type{P}, vertices::AbstractVector, rays::AbstractVector, lines::AbstractVector, lib) where {P}
    isempty(vertices) && throw(ArgumentError(
        "a V-representation needs at least one vertex (use an H-representation for the empty set)"))
    n = length(first(vertices))
    all(v -> length(v) == n, Iterators.flatten((vertices, rays, lines))) ||
        throw(DimensionMismatch("vertices, rays and lines must have the same length"))
    T = _coefftype(vertices, rays, lines)
    return P{T}(n, [Vector{T}(v) for v in vertices], [Vector{T}(r) for r in rays],
                [Vector{T}(l) for l in lines], nothing, nothing, lib, nothing, false, false)
end

Polyhedron(A::AbstractMatrix, b::AbstractVector; equations = nothing, lib::Polyhedra.Library = DefaultLib) =
    _from_h(Polyhedron, A, b, equations, lib)
Polyhedron(vertices::AbstractVector{<:AbstractVector}; rays::AbstractVector = Vector{Int}[],
           lines::AbstractVector = Vector{Int}[], lib::Polyhedra.Library = DefaultLib) =
    _from_v(Polyhedron, vertices, rays, lines, lib)

function Polytope(A::AbstractMatrix, b::AbstractVector; equations = nothing,
                  lib::Polyhedra.Library = DefaultLib, check::Bool = true)
    P = _from_h(Polytope, A, b, equations, lib)
    check && _check_bounded(P)
    return P
end
Polytope(vertices::AbstractVector{<:AbstractVector}; lib::Polyhedra.Library = DefaultLib) =
    _from_v(Polytope, vertices, Vector{Int}[], Vector{Int}[], lib)

# from src/Visualization/polyhedra.jl (_box_polytope, the box to which unbounded objects
# are clipped for drawing; concept-placement pass, 2026), written in consolidation step 5
# (Zafeirakis Zafeirakopoulos)
"""
    box(lo, hi; lib = DefaultLib) -> Polytope

The axis-parallel box `[lo, hi] = {x ∈ R^n : lo ≤ x ≤ hi}` (componentwise; `lo ≤ hi`) as a
`Polytope`, given by its H-representation `I x ≤ hi`, `-I x ≤ -lo`. The coefficient type is
taken from `lo` and `hi` (promoted; integer and rational bounds give an exact polytope). E.g.
`box([0, 0], [1, 1])` is the unit square, `box(fill(-1, n), fill(1, n))` the cube `[-1, 1]^n`.
"""
function box(lo::AbstractVector, hi::AbstractVector; lib::Polyhedra.Library = DefaultLib)
    n = length(lo)
    length(hi) == n || throw(DimensionMismatch("the corners lo and hi of a box must have the same length"))
    all(lo .<= hi) || throw(ArgumentError("the box [lo, hi] needs lo ≤ hi in every coordinate"))
    T = promote_type(eltype(lo), eltype(hi))
    A = Matrix{T}(vcat(LinearAlgebra.I(n), -LinearAlgebra.I(n)))
    b = T[hi..., (-lo)...]
    return Polytope(A, b; lib)
end

function _check_bounded(P::Polytope)
    _vrep!(P)
    isempty(P.rays) && isempty(P.lines) ||
        throw(ArgumentError("the polyhedron is unbounded, it is not a polytope"))
    return P
end

# copies between the two types (the caches are shared by value, not the backend object)
function _convert(::Type{P}, Q::Union{Polyhedron{T},Polytope{T}}) where {P,T}
    return P{T}(Q.n, Q.vertices, Q.rays, Q.lines, Q.inequalities, Q.equations, Q.lib,
                nothing, Q.hirredundant, Q.virredundant)
end
Polyhedron(P::Polytope) = _convert(Polyhedron, P)
Polyhedron(P::Polyhedron) = P
Polytope(P::Polytope) = P
Polytope(P::Polyhedron) = _check_bounded(_convert(Polytope, P))

"""
    Polyhedron(p::Polyhedra.Polyhedron; lib = Polyhedra.library(p))
    Polytope(p::Polyhedra.Polyhedron; lib = Polyhedra.library(p))

Conversion from a Polyhedra.jl polyhedron: the representations that `p` has computed are
copied (irredundant).
"""
function Polyhedron(p::Polyhedra.Polyhedron; lib::Polyhedra.Library = Polyhedra.library(p))
    return _from_backend(Polyhedron, p, lib)
end
Polytope(p::Polyhedra.Polyhedron; lib::Polyhedra.Library = Polyhedra.library(p)) =
    _check_bounded(_from_backend(Polytope, p, lib))

function _from_backend(::Type{P}, p::Polyhedra.Polyhedron, lib) where {P}
    n = Polyhedra.fulldim(p)
    T = _coefftype(Polyhedra.coefficient_type(p))
    q = Polyhedra.polyhedron(Polyhedra.vrepiscomputed(p) ? Polyhedra.vrep(p) : Polyhedra.hrep(p), lib)
    Q = P{T}(n, nothing, nothing, nothing, nothing, nothing, lib, q, false, false)
    Polyhedra.hrepiscomputed(p) && (_set_h!(Q, _read_hrep(q, T, n)...))
    Polyhedra.vrepiscomputed(p) && (_set_v!(Q, _read_vrep(q, T)...))
    return Q
end

"""
    Polyhedron(cone::PolyhedralCone; lib = DefaultLib)

The closure of the cone as a polyhedron: vertex `cone.apex`, rays the rays of the cone (their
openness flags and the sign of the cone are dropped). The entries must be numbers.
"""
function Polyhedron(cone::PolyhedralCone; lib::Polyhedra.Library = DefaultLib)
    return Polyhedron([cone.apex]; rays = isempty(cone.rays) ? Vector{Int}[] : [r.direction for r in cone.rays], lib)
end

"""
    PolyhedralCone(P::Polyhedron)

The polyhedron `P` as a (closed) cone: `P` must have exactly one vertex, the apex; its rays
are the rays of `P`, and each line `l` of `P` gives the two rays `l` and `-l`. With
`Polyhedron(A, b)` this builds a cone from any H-representation with the Polyhedra.jl backend
(`PolyhedralCone(A, b; e)` itself only inverts square systems).
"""
function PolyhedralCone(P::Polyhedron)
    V, R, L = vrepresentation(P)
    length(V) == 1 || throw(ArgumentError("the polyhedron has $(length(V)) vertices, it is not a cone"))
    rs = vcat(R, L, [-l for l in L])
    eltype(P) <: AbstractFloat && return PolyhedralCone{Float64}(rs, V[1], falses(length(rs)))
    U = all(isinteger, V[1]) ? BigInt : Rational{BigInt}
    return PolyhedralCone{U}([U.(primitive_integer_vector(_exact.(r))) for r in rs], U.(V[1]), falses(length(rs)))
end

# ---------------------------------------------------------------------------------------------
# the backend (Polyhedra.jl) and the lazy conversions

"""
    backend(P) -> Polyhedra.Polyhedron

The Polyhedra.jl polyhedron (of library `library(P)`) behind `P`, built on first use from the
representations `P` has and cached; conversions run on it.
"""
function backend(P::Union{Polyhedron{T},Polytope{T}}) where {T}
    if P.backend === nothing
        rep = if P.inequalities !== nothing
            _backend_hrep(P.inequalities..., P.equations...)
        else
            _backend_vrep(_rows(P.vertices, P.n, T), _rows(P.rays, P.n, T), _rows(P.lines, P.n, T))
        end
        P.backend = Polyhedra.polyhedron(rep, P.lib)
    end
    return P.backend
end

"""    library(P)  the Polyhedra.jl library used for the conversions of P"""
library(P::Union{Polyhedron,Polytope}) = P.lib

function _set_h!(P::Union{Polyhedron,Polytope}, A, b, C, d)
    P.inequalities = (A, b); P.equations = (C, d); P.hirredundant = true
    return P
end
function _set_v!(P::Union{Polyhedron,Polytope}, V, R, L)
    P.vertices = V; P.rays = R; P.lines = L; P.virredundant = true
    return P
end

# make sure the H-representation is known (and irredundant)
function _hrep!(P::Union{Polyhedron{T},Polytope{T}}) where {T}
    P.hirredundant || _set_h!(P, _read_hrep(backend(P), T, P.n)...)
    return P
end
# make sure the V-representation is known (and irredundant)
function _vrep!(P::Union{Polyhedron{T},Polytope{T}}) where {T}
    P.virredundant || _set_v!(P, _read_vrep(backend(P), T)...)
    return P
end

"""    vertices(P)  the vertices of P (for a polyhedron with lines: one point of each minimal face)"""
vertices(P::Union{Polyhedron,Polytope}) = _vrep!(P).vertices
"""    rays(P)  the extreme rays of P (modulo its lineality space)"""
rays(P::Union{Polyhedron,Polytope}) = _vrep!(P).rays
"""    lines(P)  a basis of the lineality space of P"""
lines(P::Union{Polyhedron,Polytope}) = _vrep!(P).lines
"""    inequalities(P) -> (A, b)  the irredundant inequalities `A x ≤ b` (the facets)"""
inequalities(P::Union{Polyhedron,Polytope}) = _hrep!(P).inequalities
"""    equations(P) -> (C, d)  the equations `C x = d` of the affine hull"""
equations(P::Union{Polyhedron,Polytope}) = _hrep!(P).equations

"""
    hrepresentation(P) -> (A, b, C, d)     P = {x : A x ≤ b, C x = d}
    vrepresentation(P) -> (vertices, rays, lines)

Both irredundant.
"""
hrepresentation(P::Union{Polyhedron,Polytope}) = (inequalities(P)..., equations(P)...)
"""    vrepresentation(P) -> (vertices, rays, lines)   the irredundant V-representation of P"""
vrepresentation(P::Union{Polyhedron,Polytope}) = (vertices(P), rays(P), lines(P))

Base.convert(::Type{Polyhedra.Polyhedron}, P::Union{Polyhedron,Polytope}) = backend(P)

# ---------------------------------------------------------------------------------------------
# basic properties

"""    ambient_dimension(P)  the n of R^n"""
ambient_dimension(P::Union{Polyhedron,Polytope}) = P.n

"""    dim(P)  the dimension of P (-1 for the empty set), computed exactly from the V-representation"""
function dim(P::Union{Polyhedron,Polytope})
    V, R, L = vrepresentation(P)
    isempty(V) && return -1
    dirs = vcat([v - V[1] for v in V[2:end]], R, L)
    isempty(dirs) && return 0
    return _rank(_exact_matrix(_rows(dirs, P.n, eltype(P))))
end

"""    isempty(P)  whether P has no point"""
Base.isempty(P::Union{Polyhedron,Polytope}) = P.vertices !== nothing ? isempty(P.vertices) : isempty(vertices(P))
"""    isbounded(P)  whether P has no rays and no lines (a polytope)"""
isbounded(P::Union{Polyhedron,Polytope}) = isempty(rays(P)) && isempty(lines(P))
isbounded(::Polytope) = true
"""    ispointed(P)  whether P has a vertex (no lines)"""
ispointed(P::Union{Polyhedron,Polytope}) = isempty(lines(P))

"""
    facets(P) -> Vector{Tuple{Vector{T},T}}

The facet-defining inequalities `(a, β)` (`a x ≤ β`) of P, irredundant. (General version of
GetFacetsOfCone of MinkowskiDecomposition, İsmail Tapan.)
"""
function facets(P::Union{Polyhedron,Polytope})
    A, b = inequalities(P)
    return [(A[i, :], b[i]) for i in 1:size(A, 1)]
end
"""    nfacets(P)  the number of facets"""
nfacets(P::Union{Polyhedron,Polytope}) = size(inequalities(P)[1], 1)

# from src/Geometry/minkowski_decomposition.jl (_integral_facet_system, its polyhedral
# part; concept-placement pass, 2026), original author Zafeirakis Zafeirakopoulos
# (consolidation step 3)
# The integral facet system (A, b) of P: its facets a x ≤ β with each row a scaled to a
# primitive integer vector and β along (`_primitive_inequality`, cones.jl); A is a
# Matrix{BigInt}, b a Vector{Rational{BigInt}}. For any polyhedron (no boundedness or
# dimension check; see `_polytope_facet_input` below for the algorithms on A x ≤ b).
function _integral_facet_system(P::Union{Polyhedron,Polytope})
    fs = [_primitive_inequality(a, β) for (a, β) in facets(P)]
    A = _rows([f[1] for f in fs], ambient_dimension(P), BigInt)
    return A, Rational{BigInt}[f[2] for f in fs]
end

# from src/Geometry/minkowski_decomposition.jl (`_type_cone_input`; clean-up of 2026, moved
# here because the chamber complex uses it as well), original author Zafeirakis Zafeirakopoulos
# (consolidation step 3)
# The input (A, b) of the algorithms on A x ≤ b (the Minkowski decomposition, CalculateSummands;
# the chamber complex, ChamberComplex) for a full-dimensional polytope P: its integral facet
# system (`_integral_facet_system`), narrowed to Matrix{Int} and Vector{Int} or
# Vector{Rational{Int}}. `what` names the algorithm in the error messages.
function _polytope_facet_input(P::Union{Polyhedron,Polytope}, what::AbstractString = "the Minkowski decomposition")
    isbounded(P) || throw(ArgumentError("$(what) needs a polytope"))
    dim(P) == ambient_dimension(P) || throw(ArgumentError(
        "$(what) needs a full-dimensional polytope (dimension $(dim(P)) in R^$(ambient_dimension(P)))"))
    A, rhs = _integral_facet_system(P)
    b = all(isinteger, rhs) ? Vector{Int}(rhs) : Vector{Rational{Int}}(rhs)
    return Matrix{Int}(A), b
end

_polytope_facet_input(p::Polyhedra.Polyhedron, what::AbstractString = "the Minkowski decomposition") =
    _polytope_facet_input(Polytope(p), what)

# ---------------------------------------------------------------------------------------------
# containment, intersection, equality

"""
    x in P

Whether the point `x` is in P (exactly for exact coefficients; with a tolerance of 1e-9 for
floating-point ones).
"""
function Base.in(x::AbstractVector, P::Union{Polyhedron,Polytope})
    length(x) == P.n || throw(DimensionMismatch("point of length $(length(x)) in a polyhedron of R^$(P.n)"))
    if P.inequalities === nothing
        _hrep!(P)
    end
    A, b = P.inequalities
    C, d = P.equations
    return all(i -> _leq(LinearAlgebra.dot(A[i, :], x), b[i]), 1:size(A, 1)) &&
           all(i -> _eq(LinearAlgebra.dot(C[i, :], x), d[i]), 1:size(C, 1))
end

# a direction r with A r ≤ 0, C r = 0 (rays), or A r = 0, C r = 0 (lines)
function _in_recession(r, P::Union{Polyhedron,Polytope}; line::Bool = false)
    A, b, C, d = hrepresentation(P)
    z = zero(eltype(P))
    all(i -> (a = LinearAlgebra.dot(A[i, :], r); line ? _eq(a, z) : _leq(a, z)), 1:size(A, 1)) &&
        all(i -> _eq(LinearAlgebra.dot(C[i, :], r), z), 1:size(C, 1))
end

"""
    issubset(P, Q)   P ⊆ Q

Whether every vertex of P is in Q, every ray in the recession cone of Q and every line in its
lineality space. (General version of IsInsideAnotherCone of MinkowskiDecomposition, İsmail
Tapan.)
"""
function Base.issubset(P::Union{Polyhedron,Polytope}, Q::Union{Polyhedron,Polytope})
    P.n == Q.n || return false
    V, R, L = vrepresentation(P)
    return all(v -> v in Q, V) && all(r -> _in_recession(r, Q), R) &&
           all(l -> _in_recession(l, Q; line = true), L)
end

"""    P == Q  the same set (P ⊆ Q and Q ⊆ P), for polyhedra and polytopes alike"""
Base.:(==)(P::Union{Polyhedron,Polytope}, Q::Union{Polyhedron,Polytope}) = issubset(P, Q) && issubset(Q, P)
# == compares sets, so the hash can only use what equal sets share
Base.hash(P::Union{Polyhedron,Polytope}, h::UInt) = hash(P.n, hash(:alcyon_Polyhedron, h))

"""
    intersect(P, Q)   P ∩ Q

The intersection, from the union of the H-representations (a Polytope if P or Q is one).
"""
function Base.intersect(P::Union{Polyhedron,Polytope}, Q::Union{Polyhedron,Polytope})
    P.n == Q.n || throw(DimensionMismatch("polyhedra of R^$(P.n) and R^$(Q.n)"))
    T = promote_type(eltype(P), eltype(Q))
    P.inequalities === nothing && _hrep!(P)
    Q.inequalities === nothing && _hrep!(Q)
    A = vcat(Matrix{T}(P.inequalities[1]), Matrix{T}(Q.inequalities[1]))
    b = vcat(Vector{T}(P.inequalities[2]), Vector{T}(Q.inequalities[2]))
    C = vcat(Matrix{T}(P.equations[1]), Matrix{T}(Q.equations[1]))
    d = vcat(Vector{T}(P.equations[2]), Vector{T}(Q.equations[2]))
    R = (P isa Polytope || Q isa Polytope) ? Polytope : Polyhedron
    return R{T}(P.n, nothing, nothing, nothing, (A, b), (C, d), P.lib, nothing, false, false)
end

# ---------------------------------------------------------------------------------------------
# Minkowski sum, translation, scaling

"""
    P + Q

The Minkowski sum `{p + q : p ∈ P, q ∈ Q}`, computed by Polyhedra.jl from the
V-representations (a Polytope if both are polytopes).
"""
function Base.:+(P::Union{Polyhedron,Polytope}, Q::Union{Polyhedron,Polytope})
    P.n == Q.n || throw(DimensionMismatch("polyhedra of R^$(P.n) and R^$(Q.n)"))
    s = Polyhedra.polyhedron(Polyhedra.vrep(backend(P)) + Polyhedra.vrep(backend(Q)), P.lib)
    T = promote_type(eltype(P), eltype(Q))
    R = (P isa Polytope && Q isa Polytope) ? Polytope : Polyhedron
    S = R{T}(P.n, nothing, nothing, nothing, nothing, nothing, P.lib, s, false, false)
    return _vrep!(S)
end

"""    translate(P, v), P + v  the translate of P by the vector v"""
function translate(P::Union{Polyhedron,Polytope}, v::AbstractVector)
    length(v) == P.n || throw(DimensionMismatch("translation vector of length $(length(v)) for R^$(P.n)"))
    T = promote_type(eltype(P), _coefftype(v))
    w = Vector{T}(v)
    vs = P.vertices === nothing ? nothing : [Vector{T}(x) + w for x in P.vertices]
    conv(x) = x === nothing ? nothing : [Vector{T}(y) for y in x]
    h = P.inequalities === nothing ? nothing :
        (Matrix{T}(P.inequalities[1]), Vector{T}(P.inequalities[2]) + Matrix{T}(P.inequalities[1]) * w)
    e = P.equations === nothing ? nothing :
        (Matrix{T}(P.equations[1]), Vector{T}(P.equations[2]) + Matrix{T}(P.equations[1]) * w)
    return typeof(P).name.wrapper{T}(P.n, vs, conv(P.rays), conv(P.lines), h, e, P.lib, nothing,
                                     P.hirredundant, P.virredundant)
end
Base.:+(P::Union{Polyhedron,Polytope}, v::AbstractVector{<:Real}) = translate(P, v)
Base.:+(v::AbstractVector{<:Real}, P::Union{Polyhedron,Polytope}) = translate(P, v)

"""    λ * P  the dilate {λ x : x ∈ P} (λ ≥ 0)"""
function Base.:*(λ::Real, P::Union{Polyhedron,Polytope})
    λ >= 0 || throw(DomainError(λ, "only non-negative dilations are supported"))
    iszero(λ) && return typeof(P).name.wrapper([zeros(eltype(P), P.n)]; lib = P.lib)
    T = promote_type(eltype(P), _coefftype(λ))
    vs = [Vector{T}(λ * x) for x in vertices(P)]
    return typeof(P).name.wrapper{T}(P.n, vs, [Vector{T}(r) for r in rays(P)],
                                     [Vector{T}(l) for l in lines(P)], nothing, nothing, P.lib,
                                     nothing, false, true)
end
Base.:*(P::Union{Polyhedron,Polytope}, λ::Real) = λ * P

# ---------------------------------------------------------------------------------------------
# display

function Base.show(io::IO, P::Union{Polyhedron{T},Polytope{T}}) where {T}
    name = P isa Polytope ? "Polytope" : "Polyhedron"
    print(io, name, "{", T, "} in R^", P.n)
    if P.vertices !== nothing
        print(io, " with ", length(P.vertices), " vertices")
        P isa Polytope || print(io, ", ", length(P.rays), " rays, ", length(P.lines), " lines")
    end
    if P.inequalities !== nothing
        print(io, P.vertices === nothing ? " with " : " and ", size(P.inequalities[1], 1),
              " inequalities, ", size(P.equations[1], 1), " equations")
    end
end
