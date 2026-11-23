# Polyhedral cones: rays, the PolyhedralCone type and everything about cones.
#
# Part of alcyon.Geometry (module file src/Geometry/Geometry.jl). Consolidation step 1
# (reorganization by mathematical concept) gathered here the cone code that was spread over
# the tree. Authors and origin of the code in this file:
#
#  - İsmail Tapan's Polyhedral Omega implementation (https://github.com/ismltpn/POGA), files
#    of packages/LinearAlgebra/PolyhedralOmega/src/: Cone.jl (Ray, Cone in canonical form, ==,
#    flip, isforward, primitive, vrep_matrix; this file is that one, moved with git mv),
#    CombinationOfCones.jl, EliminateCoordinates.jl, EnumerateFundamentalParallelepiped.jl,
#    ComputeRationalFunction.jl, SubstituteUtils.jl. It is the finished version of the
#    Polyhedral Omega prototype of Zafeirakis Zafeirakopoulos (2023-05) with Expr support by
#    İsmail Tapan (2023-10).
#  - İsmail Tapan, its Symbolics.jl version (the repository's `symbolic.jl` branch),
#    packages/LinearAlgebra/POGASymbolic/src/: its copies of the files above (merged into the
#    same functions here), ComputeRationalFunction with given variables, substitute_cone.
#    (The functions ComputeRationalFunction and ComputeRationalFunctionStr, compatibility
#    wrappers since consolidation step 4, were removed in 2026: `generating_function(cone,
#    fpp)` with `to_fraction`, `to_expression` or `expression_string`.)
#  - Zafeirakis Zafeirakopoulos, alcyon (2021; PO restructuring 2023), with docstrings by
#    Sena Erdoğan (2022) and Expr edits by İsmail Tapan (2023):
#    packages/Geometry/src/Cone.jl (Cone with H-representation A, b, e, the cone properties
#    simplicial/pointed/fulldimensional/forward, FP, det, isforward(::Cone)) and
#    packages/Geometry/src/Ray.jl (Ray built from Point/Vertex, flip!). Those two files were
#    removed; their content is merged below.
#  - Consolidation step 1 (2026): one Ray type, PolyhedralCone{T} (was Cone), hash, lazy
#    H-representation, cone properties, caching, bug fixes (marked "consolidation step 1").
#  - İsmail Tapan, MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition):
#    the helpers on cones given
#    as Polyhedra.jl polyhedra of its src/Helpers.jl (SelectPointInsideCone, GetFacetsOfCone,
#    GetFacetNormalsOfCone, CompareCones, IsInsideAnotherCone, IsInsideAnotherCone2,
#    RaysOfFacets), the second-to-last section of this file;
#    moved here from polyhedra_backend.jl in the concept-placement pass (2026).
#  - XLVII-47 (git name; email mucahitucer), alcyon-lab branch minkDecomp (2022), ported off
#    Oscar in the clean-up of 2026: the generic helpers on Polyhedra.jl polyhedra of the chamber
#    complex by basis cones (null space, ker(Aᵀ), R^m, membership, containment `issubseth` /
#    `issubsetv`), the last section of this file (from minkowski_alternatives.jl, folded into
#    the concept files in the same clean-up).
#
# Conventions. A PolyhedralCone{T} is the set
#     { apex + Σ_j λ_j rays[j] : λ_j ≥ 0, and λ_j > 0 when openness[j] }
# with a `sign` (true = +) used when cones are added in a CombinationOfCones. Its rays are kept
# in canonical form: primitive (integral entries divided by their gcd) and sorted, with the
# openness flags permuted along. Two cones are == when apex, rays and openness agree (the sign
# is not compared; CombinationOfCones uses it for cancellation).
# H-representation (A, b, e): the cone is { x : A x ≥ b } where row i is a strict inequality
# when e[i] is false (e[i] == true means closed). It is optional and computed on demand
# (`hrepresentation`); `PolyhedralCone(A, b; e)` builds a cone from it.

export Ray, PolyhedralCone, AbstractCone, CombinationOfCones,
    flip, flip!, isforward, primitive, vrep_matrix, hrepresentation,
    issimplicial, ispointed, isfulldimensional, ambient_dimension,
    MacmahonLifting, EliminateLastCoordinate, EliminateCoordinates,
    ParametricCombinationOfCones, parametric_eliminate_coordinates, substitute_combination,
    consistent_guards,
    EnumerateFundamentalParallelepiped,
    generating_function, cone_generating_functions, substitute_cone

# =============================================================================================
# Ray
# =============================================================================================

"""
    Ray{T}(direction, apex = zeros)
    Ray(direction[, apex])

A ray: a `direction` vector and an `apex` (the origin by default). The direction and apex can
also be given as points (`Point`, `Vertex`; alcyon's old Ray stored them so).

From İsmail Tapan's Polyhedral Omega implementation, src/Cone.jl, merged with alcyon's packages/Geometry/src/Ray.jl
(Zafeirakis Zafeirakopoulos; Point/Vertex constructors).
"""
struct Ray{T}
    direction::Vector{T}
    apex::Vector{T}

    function Ray{T}(direction::AbstractVector, apex::AbstractVector) where {T}
        length(direction) == length(apex) ||
            throw(DimensionMismatch("ray direction and apex have different lengths"))
        new{T}(Vector{T}(direction), Vector{T}(apex))   # copies: rays do not alias their input
    end
end

# from İsmail Tapan's Polyhedral Omega implementation, src/Cone.jl
Ray{T}(direction::AbstractVector) where {T} = Ray{T}(direction, T[zero(x) for x in direction])
Ray{T}(ray::Ray) where {T} = Ray{T}(ray.direction, ray.apex)
Ray(direction::AbstractVector{T}) where {T} = Ray{T}(direction)
Ray(direction::AbstractVector{T}, apex::AbstractVector{S}) where {T,S} =
    Ray{promote_type(T, S)}(direction, apex)

# from alcyon packages/Geometry/src/Ray.jl (Zafeirakis Zafeirakopoulos): direction and apex
# given as points (`Point`, `Vertex`; one method each on `AbstractPoint` since the
# concept-placement pass unified the point types in points.jl)
_point_coordinates(x::AbstractPoint) = x.coordinates
_point_coordinates(x::AbstractVector) = x
Ray{T}(direction::AbstractPoint) where {T} = Ray{T}(direction.coordinates)
Ray{T}(direction::Union{AbstractVector,AbstractPoint}, apex::AbstractPoint) where {T} =
    Ray{T}(_point_coordinates(direction), apex.coordinates)
Ray(direction::AbstractPoint) = Ray(direction.coordinates)
Ray(direction::Union{AbstractVector,AbstractPoint}, apex::AbstractPoint) =
    Ray(_point_coordinates(direction), apex.coordinates)

# from İsmail Tapan's Polyhedral Omega implementation, src/Cone.jl (alcyon's Ray.jl had the same operations)
function Base.:+(ray1::Ray{T}, ray2::Ray) where {T}
    return Ray{T}(ray1.direction + ray2.direction, ray1.apex + ray2.apex)
end

function Base.:-(ray1::Ray{T}, ray2::Ray) where {T}
    return Ray{T}(ray1.direction - ray2.direction, ray1.apex - ray2.apex)
end

function Base.:*(ray::Ray{T}, scalar::Number) where {T}
    return Ray{T}(ray.direction .* scalar, ray.apex)
end

function Base.:*(scalar::Number, ray::Ray{T}) where {T}
    return ray * scalar
end

function Base.:*(ray::Ray{T}, scalar::Symbolic) where {T}
    return Ray{T}(ray.direction .* scalar.val, ray.apex)
end

function Base.:*(scalar::Symbolic, ray::Ray{T}) where {T}
    return ray * scalar
end

function Base.:-(ray::Ray{T}) where {T}
    return ray * -1
end

# Entry equality that also works for entries whose == is symbolic (Symbolics.Num): then the
# structural isequal is used. (The Symbolics.jl version of the Polyhedral Omega implementation
# compared with === for this reason, which made
# equal cones unequal.)
_entry_eq(x, y) = (r = x == y; r isa Bool ? r : isequal(x, y))
_vec_eq(a::AbstractVector, b::AbstractVector) =
    length(a) == length(b) && all(_entry_eq(x, y) for (x, y) in zip(a, b))

function Base.:(==)(r1::Ray, r2::Ray)
    return _vec_eq(r1.direction, r2.direction) && _vec_eq(r1.apex, r2.apex)
end
Base.hash(r::Ray, h::UInt) = hash(r.apex, hash(r.direction, hash(:Ray, h)))

function Base.show(io::IO, r::Ray{T}) where {T}
    direction = join(repr.(r.direction), ", ")
    apex = join(repr.(r.apex), ", ")
    print(io, "Ray{::$(T)} ($(direction)) apex: ($(apex))")
end

"""
    flip(ray)

The ray with the opposite direction (same apex).
"""
function flip(ray::Ray{T}) where {T}
    # consolidation step 1: the apex is kept (both the Polyhedral Omega implementation's and alcyon's flip dropped it)
    return Ray{T}([-e for e in ray.direction], ray.apex)
end

"""
    flip!(ray)

Reverse the direction of `ray` in place. (Do not use it on a ray of a cone: the cone keeps its
rays in canonical order; use `flip!(cone)`.)
"""
function flip!(ray::Ray)
    # from alcyon packages/Geometry/src/Ray.jl; consolidation step 1: fixed, it assigned to a
    # field of the immutable Ray (an error); the direction vector is now negated in place
    ray.direction .= .-ray.direction
    return ray
end

"""
    isforward(ray)

Whether the first non-zero entry of the direction is positive (`nothing` for the zero ray).
"""
function isforward(ray::Ray)
    for e in ray.direction
        if e == 0
            continue
        elseif e > 0
            return true
        else
            return false
        end
    end
end

"""
    primitive(ray)

The ray scaled so that the gcd of its integral entries is 1 (non-integral entries are not
used for the gcd). From İsmail Tapan's Polyhedral Omega implementation and alcyon (Zafeirakis Zafeirakopoulos).
"""
function primitive(ray::Ray{T}) where {T}
    filtered_coordinates = collect(map(x -> Integer(x), filter(x -> isinteger(x), ray.direction)))
    if isempty(filtered_coordinates)
        return ray
    end
    g = gcd(filtered_coordinates)
    if g == 0
        g = 1
    end
    # consolidation step 1: floating-point entries are divided with / (`//` is undefined for
    # floats, so float rays failed)
    return Ray{T}(convert(Vector{T}, [e isa AbstractFloat ? e / g : e // g for e in ray.direction]), ray.apex)
end

# =============================================================================================
# PolyhedralCone
# =============================================================================================

using ..Citation: cite       # the papers implemented here, cited inside the functions

# from alcyon packages/Geometry/src/Cone.jl (Zafeirakis Zafeirakopoulos)
abstract type ConeProperty end
abstract type simplicial <: ConeProperty end
abstract type pointed <: ConeProperty end
abstract type fulldimensional <: ConeProperty end
abstract type forward <: ConeProperty end

"""
    AbstractCone <: AbstractPolyhedron

Supertype of cones; [`PolyhedralCone`](@ref) is its concrete type.
"""
abstract type AbstractCone <: AbstractPolyhedron end

"""
    PolyhedralCone{T}(rays, apex, openness = all false, sign = true)
    PolyhedralCone(rays, apex[, openness[, sign]])
    PolyhedralCone(A, b; e = nothing)

A (half-open, signed) polyhedral cone `{apex + Σ λ_j rays[j] : λ_j ≥ 0, λ_j > 0 if openness[j]}`.
`rays` are vectors or `Ray`s; they are stored primitive and sorted (canonical form). The entry
type `T` can be numeric, `alcyon.Arithmetic.Symbolic{QQ}` (symbolic apex) or Symbolics.jl `Num`.

`PolyhedralCone(A, b; e)` builds the cone `{x : A x ≥ b}` (row i strict when `e[i]` is false;
`e` defaults to all true) from an H-representation; `A` must be square and invertible
(a full-dimensional simplicial cone).

Cached data (filled on demand): the H-representation `A, b, e`, `properties` (simplicial,
pointed, fulldimensional, forward), `FP` (the lattice points of the fundamental
parallelepiped) and `det` (their number).

From the `Cone` of İsmail Tapan's Polyhedral Omega implementation merged with alcyon's `Cone` (Zafeirakis Zafeirakopoulos).
"""
mutable struct PolyhedralCone{T} <: AbstractCone
    # V-representation (from the Polyhedral Omega implementation, src/Cone.jl)
    rays::Vector{Ray{T}}
    apex::Vector{T}
    openness::Vector{Bool}   # alcyon's Cone called it `openess`

    # Extra
    sign::Bool  # true means positive

    # H-representation (from alcyon's Cone): { x : A x ≥ b }, e[i] == false: row i strict
    A::Union{Nothing,Matrix{T}}
    b::Union{Nothing,Vector{T}}
    e::Union{Nothing,Vector{Bool}}

    # Properties (from alcyon's Cone): ConeProperty => holds?, filled on demand
    properties::Dict{DataType,Bool}

    # Computed quantities (from alcyon's Cone)
    FP::Union{Nothing,Vector{Vector{Int}}}
    det::Union{Nothing,BigInt}

    function PolyhedralCone{T}(rays::AbstractVector, apex::AbstractVector,
                               openness::AbstractVector{Bool} = falses(length(rays)),
                               sign::Bool = true) where {T}
        length(openness) == length(rays) ||
            throw(ArgumentError("a cone needs one openness flag per ray"))
        ray_objects = Ray{T}[Ray{T}(ray) for ray in rays]
        sorted_rays, sorted_openness = _sort_rays(ray_objects, collect(Bool, openness))
        new{T}(sorted_rays, Vector{T}(apex), sorted_openness, sign,
               nothing, nothing, nothing, Dict{DataType,Bool}(), nothing, nothing)
    end
end

# from İsmail Tapan's Polyhedral Omega implementation, src/Cone.jl: rays primitive, sorted, openness permuted along
function _sort_rays(rays::Vector{Ray{T}}, openness::Vector{Bool})::Tuple{Vector{Ray{T}},Vector{Bool}} where {T}
    paired = sort!([(primitive(rays[i]), openness[i]) for i in 1:length(rays)], lt=(x, y) -> isless(x[1].direction, y[1].direction))
    sorted_rays = [p[1] for p in paired]
    sorted_openness = [p[2] for p in paired]
    return sorted_rays, sorted_openness
end

# untyped constructors (the Polyhedral Omega implementation's Cone(rays, apex, openness, sign)
# and alcyon's Cone(...))
PolyhedralCone(rays::AbstractVector{Ray{T}}, apex::AbstractVector{S}, args...) where {T,S} =
    PolyhedralCone{promote_type(T, S)}(rays, apex, args...)
PolyhedralCone(rays::AbstractVector{<:AbstractVector{T}}, apex::AbstractVector{S}, args...) where {T,S} =
    PolyhedralCone{promote_type(T, S)}(rays, apex, args...)
# apex given as a point (alcyon's Cone stored it as a Vertex)
PolyhedralCone(rays::AbstractVector, apex::AbstractPoint, args...) = PolyhedralCone(rays, apex.coordinates, args...)
PolyhedralCone{T}(rays::AbstractVector, apex::AbstractPoint, args...) where {T} =
    PolyhedralCone{T}(rays, apex.coordinates, args...)

# ---------------------------------------------------------------------------------------------
# exact linear algebra helpers (consolidation step 1): `_exact`, `_exact_matrix`, `_rank` are
# in alcyon.LinearAlgebra (src/LinearAlgebra/exact_linear_algebra.jl) since the
# concept-placement pass, imported by Geometry.jl

# the positive multiple of a rational vector that is a primitive integer vector:
# `primitive_integer_vector` of alcyon.Arithmetic (numbers.jl; here as `_primitive_integer`
# until the concept-placement pass), imported by Geometry.jl

# from src/Geometry/cones.jl (hrepresentation) and minkowski_decomposition.jl
# (_integral_facet_system), where the same row scaling was inlined twice; concept-placement
# pass (2026), original author Zafeirakis Zafeirakopoulos (consolidation steps 1 and 3)
# The inequality a x (≤ or ≥) β scaled so that its row is a primitive integer vector:
# (primitive_integer_vector(a), β scaled along), exact. A zero row keeps β (as Rational{BigInt}).
function _primitive_inequality(a::AbstractVector, β)
    aq = _exact.(a)
    r = primitive_integer_vector(aq)
    k = findfirst(!iszero, aq)
    return (r, k === nothing ? _exact(β) : _exact(β) * r[k] / aq[k])
end

# ---------------------------------------------------------------------------------------------
# H-representation (from alcyon's Cone(A, b; e), Zafeirakis Zafeirakopoulos)

function PolyhedralCone(A::AbstractMatrix{T}, b::AbstractVector{S}; e::Union{Nothing,AbstractVector{Bool}} = nothing) where {T,S}
    # consolidation step 1: fixed. alcyon's constructor had the keyword default
    # `e::Vector{Bool}=Nothing` (a MethodError without e), the range `1::size(b)[1]`, and passed
    # the type `Nothing` and A, b, e into the wrong fields. Now the V-representation is computed
    # (for a square invertible A) and the H-representation is kept.
    m, n = size(A)
    m == length(b) || throw(DimensionMismatch("A has $(m) rows but b has $(length(b)) entries"))
    e = e === nothing ? fill(true, m) : collect(Bool, e)
    length(e) == m || throw(DimensionMismatch("A has $(m) rows but e has $(length(e)) entries"))
    m == n || throw(ArgumentError("only square (simplicial, full-dimensional) H-representations are supported"))
    Aq = _exact_matrix(A)
    _rank(Aq) == n || throw(ArgumentError("the matrix A of the H-representation must be invertible"))
    Ainv = inv(Aq)
    apex = Ainv * _exact.(b)                      # the vertex: A apex = b
    rays = [primitive_integer_vector(Ainv[:, j]) for j in 1:n]   # A rays[j] = (multiple of) e_j
    openness = .!e                               # row j strict <=> λ_j > 0
    R = promote_type(T, S)
    U = all(isinteger, apex) ? R : promote_type(R, Rational{Int})
    cone = PolyhedralCone{U}([U.(r) for r in rays], U.(apex), openness, true)
    cone.A, cone.b, cone.e = Matrix{U}(A), Vector{U}(b), e
    return cone
end

"""
    hrepresentation(cone) -> (A, b, e)

The H-representation `{x : A x ≥ b}` (`e[i] == false`: row i strict), computed on first use
and cached in the cone. Full-dimensional simplicial cones (also half-open ones) are inverted
exactly; other closed cones are converted with the Polyhedra.jl backend of `Polyhedron`
(consolidation step 3; the rows are then irredundant, equations appear as two rows).
"""
function hrepresentation(cone::PolyhedralCone{T}) where {T}
    if cone.A === nothing && !(issimplicial(cone) && isfulldimensional(cone))
        # consolidation step 3: other closed cones through the Polyhedra.jl backend
        any(cone.openness) && throw(ArgumentError(
            "the H-representation of a half-open cone is only computed for full-dimensional simplicial cones"))
        P = Polyhedron(cone)
        A, b, C, d = hrepresentation(P)                 # A x ≤ b, C x = d
        rows = vcat(_vectors(-A, eltype(P)), _vectors(C, eltype(P)), _vectors(-C, eltype(P)))
        rhs = vcat(-b, d, -d)
        Aq = isempty(rows) ? zeros(Rational{BigInt}, 0, ambient_dimension(cone)) :
             _exact_matrix(_rows(rows, ambient_dimension(cone), eltype(P)))
        # primitive integer rows, b scaled along
        scaled = [_primitive_inequality(Aq[i, :], rhs[i]) for i in 1:size(Aq, 1)]
        cone.A = isempty(scaled) ? zeros(T, 0, ambient_dimension(cone)) : Matrix{T}(_rows([x[1] for x in scaled], ambient_dimension(cone), BigInt))
        cone.b = T[x[2] for x in scaled]
        cone.e = fill(true, length(scaled))
    elseif cone.A === nothing
        V = _exact_matrix(vrep_matrix(cone))
        W = inv(V)                                    # λ = W (x - apex)
        rows = [primitive_integer_vector(W[i, :]) for i in 1:size(W, 1)]
        A = Matrix{T}(permutedims(reduce(hcat, rows)))
        cone.A = A
        cone.b = Vector{T}(A * cone.apex)
        cone.e = .!cone.openness
    end
    return cone.A, cone.b, cone.e
end

# ---------------------------------------------------------------------------------------------
# equality, display (from the Polyhedral Omega implementation, src/Cone.jl)

function Base.:(==)(c1::PolyhedralCone, c2::PolyhedralCone)
    # consolidation step 1: the Symbolics.jl version compared with .=== (always false for equal rays)
    return _vec_eq(c1.apex, c2.apex) && c1.rays == c2.rays && c1.openness == c2.openness
end
Base.hash(c::PolyhedralCone, h::UInt) = hash(c.openness, hash(c.rays, hash(c.apex, hash(:PolyhedralCone, h))))

function Base.summary(io::IO, c::PolyhedralCone{T}) where {T}
    print(io, "Cone: ")
    print(io, "{ R: ")
    for ray in c.rays
        print(io, "$(ray.direction)")
    end
    print(io, " ")
    print(io, "A: $(c.apex) ")
    print(io, "O: $(c.openness) ")
    print(io, "($(c.sign ? '+' : '-')) }")
end

function Base.show(io::IO, c::PolyhedralCone{T}) where {T}
    println(io, "PolyhedralCone{::$(T)}")
    println(io, "Rays:")
    for ray in c.rays
        println(io, "\t$(ray)")
    end
    println(io, "Apex:")
    println(io, "\t$(c.apex)")
    println(io, "Openness:")
    println(io, "\t$(c.openness)")
    println(io, "Sign:")
    print(io, "\t$(c.sign ? '+' : '-')")
end

"""
    vrep_matrix(cone)

The matrix whose columns are the rays of the cone.
"""
function vrep_matrix(cone::PolyhedralCone{T}) where {T}
    if isempty(cone.rays) || isempty(cone.apex)
        throw(ArgumentError("Cone must have rays and apex defined for V-rep."))
    end

    dim = length(cone.rays[1].direction)
    vrep = Matrix{T}(undef, dim, length(cone.rays))

    for (i, ray) in enumerate(cone.rays)
        vrep[:, i] = ray.direction
    end

    return vrep
end

# ---------------------------------------------------------------------------------------------
# properties (alcyon's ConeProperty types; consolidation step 1: computed and cached)

ambient_dimension(cone::PolyhedralCone) = length(cone.apex)

function _property!(f, cone::PolyhedralCone, P::DataType)
    get!(() -> f(), cone.properties, P)
end

_ray_rank(cone::PolyhedralCone) = isempty(cone.rays) ? 0 : _rank(_exact_matrix(vrep_matrix(cone)))

"""    dim(cone)  the dimension of the cone (the rank of its rays; consolidation step 3)"""
dim(cone::PolyhedralCone) = _ray_rank(cone)

"whether the rays of the cone are linearly independent"
issimplicial(cone::PolyhedralCone) = _property!(cone, simplicial) do
    _ray_rank(cone) == length(cone.rays)
end

"whether the rays of the cone span the ambient space"
isfulldimensional(cone::PolyhedralCone) = _property!(cone, fulldimensional) do
    _ray_rank(cone) == ambient_dimension(cone)
end

"""
    ispointed(cone)

Whether the cone contains no line. Simplicial cones are pointed; otherwise this is decided
exactly with Polyhedra.jl and CDDLib (lineality of the conic hull of the rays).
"""
ispointed(cone::PolyhedralCone) = _property!(cone, pointed) do
    isempty(cone.rays) && return true
    issimplicial(cone) && return true
    rs = [_exact.(r.direction) for r in cone.rays]
    p = JuliaPolyhedra.polyhedron(JuliaPolyhedra.conichull(rs...), CDDLib.Library(:exact))
    JuliaPolyhedra.detectvlinearity!(p)
    JuliaPolyhedra.nlines(p) == 0
end

"""
    isforward(cone)

Whether every ray of the cone is forward (its first non-zero entry is positive).
"""
function isforward(cone::PolyhedralCone)
    cite("DBLP:journals/corr/BreuerZ15")   # Polyhedral Omega: forward cones
    # from alcyon packages/Geometry/src/Cone.jl; consolidation step 1: fixed, it read the
    # never-initialized `properties` field (UndefRefError) and its test was inverted
    return _property!(cone, forward) do
        all(r -> isforward(r) === true, cone.rays)
    end
end

"""
    flip(cone)

The forward cone obtained by reversing every backward ray; each reversal toggles the ray's
openness and the sign. (Brion's / Lawrence–Varchenko flip; the cone's generating function is
unchanged up to the sign.)
"""
function flip(cone::PolyhedralCone{T}) where {T}
    cite("DBLP:journals/corr/BreuerZ15")   # Polyhedral Omega: the flip of the backward rays
    # from İsmail Tapan's Polyhedral Omega implementation, src/Cone.jl (alcyon's flip(::Cone)
    # was the same)
    sign::Bool = false
    openness = deepcopy(cone.openness)
    rays = deepcopy(cone.rays)
    for i in 1:size(cone.rays, 1)
        if !isforward(cone.rays[i])
            # change direction
            rays[i] = flip(cone.rays[i])
            # change openness
            openness[i] = !cone.openness[i]
            # change sign
            sign = !sign
        end
    end
    return PolyhedralCone{T}(rays, cone.apex, openness, xor(sign, cone.sign))
end

"""
    flip!(cone)

`flip` in place (alcyon's documented `flip!(cone)`; consolidation step 1: implemented).
"""
function flip!(cone::PolyhedralCone)
    cite("DBLP:journals/corr/BreuerZ15")   # Polyhedral Omega: the flip of the backward rays
    f = flip(cone)
    cone.rays, cone.openness, cone.sign = f.rays, f.openness, f.sign
    cone.A = cone.b = cone.e = nothing
    empty!(cone.properties)
    cone.FP = nothing
    cone.det = nothing
    return cone
end

# =============================================================================================
# Combinations of cones (signed sums with cancellation)
# from İsmail Tapan's Polyhedral Omega implementation, src/CombinationOfCones.jl
# =============================================================================================

"""
    CombinationOfCones{T}()

A formal integer combination of cones: a list of `cone => count` pairs. Adding a cone with the
same sign increases its count, with the opposite sign decreases it (cancellation).
"""
struct CombinationOfCones{T}
    cones::Vector{Pair{PolyhedralCone{T},Int}}

    function CombinationOfCones(cones::Vector{Pair{PolyhedralCone{T},Int}}) where {T}
        new{T}(cones)
    end

    function CombinationOfCones{T}() where {T}
        new{T}([])
    end
end

function Base.:(+)(combination::CombinationOfCones{T}, cone::PolyhedralCone{T}) where {T}
    newcones::Vector{Pair{PolyhedralCone{T},Int}} = []
    found = false
    for (c, count) in combination.cones
        if cone == c
            found = true
            if c.sign == cone.sign
                push!(newcones, Pair(c, count + 1))
            else
                if count - 1 != 0
                    push!(newcones, Pair(c, count - 1))
                end
            end
        else
            push!(newcones, Pair(c, count))
        end
    end
    if !found
        push!(newcones, Pair(cone, 1))
    end
    return CombinationOfCones(newcones)
end

function Base.:(+)(combination::CombinationOfCones{T}, cone::Pair{PolyhedralCone{T},Int}) where {T}
    c, count = cone
    for i in 1:count
        combination += c
    end
    return combination
end

function Base.:(+)(combination1::CombinationOfCones{T}, combination2::CombinationOfCones{T}) where {T}
    combination = CombinationOfCones(combination1.cones)
    for pair in combination2.cones
        combination += pair
    end
    return combination
end

function Base.:(+)(combination::CombinationOfCones{T}, cones::Vector{PolyhedralCone{T}}) where {T}
    for cone in cones
        combination += cone
    end
    return combination
end

Base.length(c::CombinationOfCones) = length(c.cones)
Base.isempty(c::CombinationOfCones) = isempty(c.cones)

function Base.show(io::IO, c::CombinationOfCones{T}) where {T}
    println(io, "CombinationOfCone{::$(T)}: ")
    for (cone, count) in c.cones
        println(io, "\t$(summary(cone)) x $(count)")
    end
end

# =============================================================================================
# MacMahon lifting (the cone of a linear system A x ≥ b, x ≥ 0)
# from packages/LinearAlgebra/polyhedral_omega.jl (concept-placement pass, 2026: the MacMahon
# lifting and the elimination are functions on cones; the solving algorithm Polyhedral Omega is
# in src/LinearAlgebra/polyhedral_omega.jl since 2026), original author İsmail Tapan, his Polyhedral Omega
# implementation (github.com/ismltpn/POGA), src/MacmahonLifting.jl; the positional objective
# form from its Symbolics.jl version (İsmail Tapan)
# =============================================================================================

_identity_matrix(::Type{T}, n::Int) where {T} = T[i == j ? one(T) : zero(T) for i in 1:n, j in 1:n]

"""
    MacmahonLifting(A, b)

The MacMahon lifting of the system `A x ≥ b`: the cone in `R^(n+m)` with apex `(0, -b)` and
rays the columns of `[I; A]`. From İsmail Tapan's Polyhedral Omega implementation,
src/MacmahonLifting.jl (it required `T<:Value`, its Symbolics.jl version `T<:Number`;
consolidation step 1: any entry type).
"""
function MacmahonLifting(A::Base.Matrix{T}, b::Base.Vector{T})::PolyhedralCone{T} where {T}
    cite("DBLP:journals/corr/BreuerZ15")   # Polyhedral Omega: the MacMahon lifting
    size_a = size(A)
    Id = _identity_matrix(T, size_a[2])
    new_matrix = vcat(Id, A)
    apex = append!(zeros(T, size_a[2]), -b)
    openness = zeros(Bool, size_a[2])
    rays = [Base.Vector{T}(c) for c in eachcol(new_matrix)]
    return PolyhedralCone{T}(rays, apex, openness)
end

"""
    MacmahonLifting(A, b, f, sym)
    MacmahonLifting(A, b, f; symbol = :a)

The MacMahon lifting with an objective row `f`: an extra coordinate between the variables and
the constraints, with the symbolic apex entry `sym` (a `Symbolic` symbol, or e.g. a Symbolics.jl
variable). From İsmail Tapan's Polyhedral Omega implementation (keyword `symbol`; consolidation
step 1: the apex entry is `Value(symbol)` instead of an `Expr(symbol)`) and its Symbolics.jl
version (positional `sym`). The objective form is used by the integer optimization of
`alcyon.Optimization` (`solve(S, f, values)`).
"""
function MacmahonLifting(A::Base.Matrix{T}, b::Base.Vector{T}, f::Base.Vector{T}, sym)::PolyhedralCone{T} where {T}
    size_a = size(A)
    Id = _identity_matrix(T, size_a[2])
    new_matrix = vcat(Id, transpose(f), A)
    apex = append!(zeros(T, size_a[2]), T[sym], -b)
    openness = zeros(Bool, size_a[2])
    rays = [Base.Vector{T}(c) for c in eachcol(new_matrix)]
    return PolyhedralCone{T}(rays, apex, openness)
end

function MacmahonLifting(A::Base.Matrix{T}, b::Base.Vector{T}, f::Base.Vector{T}; symbol::Symbol=Symbol('a'))::PolyhedralCone{T} where {T<:Symbolic}
    return MacmahonLifting(A, b, f, T(symbol))
end

# =============================================================================================
# Elimination of coordinates (projection of a cone, as a combination of cones)
# from İsmail Tapan's Polyhedral Omega implementation, src/EliminateCoordinates.jl; it required
# T<:Value and its Symbolics.jl version T<:Number (same code otherwise), merged into one
# generic version
# =============================================================================================

"""
    EliminateLastCoordinate(cone) -> CombinationOfCones

The combination of (forward) cones whose sum is the projection of `cone` that drops its last
coordinate, intersected with the halfspace (last coordinate ≥ 0) as in Polyhedral Omega.
"""
function EliminateLastCoordinate(cone::PolyhedralCone{T})::CombinationOfCones{T} where {T}
    cite("DBLP:journals/corr/BreuerZ15")   # Polyhedral Omega: the elimination step
    return _eliminate_last(cone, !(cone.apex[end] < 0))
end

# The elimination step with the sign of the last apex entry given: `nonneg` is whether
# `cone.apex[end] ≥ 0` (EliminateLastCoordinate decides it from the number; the parametric
# elimination follows both branches when the entry is symbolic). 2026, Zafeirakis
# Zafeirakopoulos: the body of EliminateLastCoordinate (İsmail Tapan), with its two tests of
# the sign of the last apex entry replaced by `nonneg`.
function _eliminate_last(cone::PolyhedralCone{T}, nonneg::Bool)::CombinationOfCones{T} where {T}
    result = CombinationOfCones{T}()
    last_apex = cone.apex[end]
    indices = []
    if !nonneg
        for j in eachindex(cone.rays)
            if cone.rays[j].direction[end] > 0
                push!(indices, j)
            end
        end
    else
        for j in eachindex(cone.rays)
            if cone.rays[j].direction[end] < 0
                push!(indices, j)
            end
        end
        rays = collect(map(r -> Ray{T}(r.direction[1:end-1], r.apex[1:end-1]), cone.rays))
        result += PolyhedralCone{T}(rays, cone.apex[1:end-1], cone.openness[:], cone.sign)
    end
    for j in indices
        ray_j = cone.rays[j]
        rays = Vector{Ray{T}}([])
        for (i, ray_i) in enumerate(cone.rays)
            sign = nonneg ? 1 : -1
            if i == j
                ray = -sign * ray_i
            else
                ray = sign * (ray_j * ray_i.direction[end] - ray_i * ray_j.direction[end])
            end
            reduced_ray = primitive(Ray{T}(ray.direction[1:end-1], ray.apex[1:end-1]))
            push!(rays, reduced_ray)
        end

        apex = Vector{T}(cone.apex - (last_apex // ray_j.direction[end]) .* ray_j.direction)
        reduced_apex = apex[1:end-1]

        openness = deepcopy(cone.openness)
        openness[j] = false

        new_cone = PolyhedralCone{T}(rays, reduced_apex, openness, cone.sign)
        new_cone = flip(new_cone)
        result += new_cone
    end
    return result
end

"""
    EliminateCoordinates(cone, k) -> CombinationOfCones

Eliminate the last `k` coordinates of `cone` (`EliminateLastCoordinate` `k` times).
"""
function EliminateCoordinates(cone::PolyhedralCone{T}, k::Int)::CombinationOfCones{T} where {T}
    cite("DBLP:journals/corr/BreuerZ15")   # Polyhedral Omega: the elimination of the λ coordinates
    combination = CombinationOfCones{T}()
    combination += cone
    for i = 1:k
        innercombination = CombinationOfCones{T}()
        for (cone, count) in combination.cones
            res = EliminateLastCoordinate(cone)
            for j in 1:count
                innercombination += res
            end
        end
        combination = innercombination
    end
    return combination
end

# =============================================================================================
# Parametric elimination: symbols in the apex entries that are eliminated (a symbolic right-hand
# side `b` of `A x ≥ b`). 2026, Zafeirakis Zafeirakopoulos.
# The elimination step depends on the sign of the last apex entry. When that entry is symbolic
# both branches are followed, each guarded by its condition on the parameters; for given values
# of the parameters the cones whose guards hold are exactly those of the numeric elimination.
# =============================================================================================

"""
    ParametricCombinationOfCones{T}

A combination of cones whose apexes contain symbols (parameters), each cone with the guards
under which it is present: a list of `(guards, cone, count)`, where `guards` is a vector of
`expr => nonneg` pairs, the condition `expr ≥ 0` (`nonneg` true) or `expr < 0` (`nonneg`
false) on the parameters; built by the parametric elimination, every guard set is consistent. For values of the parameters, the cones whose guards hold form the
`CombinationOfCones` that [`EliminateCoordinates`](@ref) gives for those values
([`substitute_combination`](@ref)). Built by [`parametric_eliminate_coordinates`](@ref).
"""
struct ParametricCombinationOfCones{T}
    cones::Vector{Tuple{Vector{Pair{T,Bool}},PolyhedralCone{T},Int}}
end
ParametricCombinationOfCones{T}() where {T} =
    ParametricCombinationOfCones{T}(Tuple{Vector{Pair{T,Bool}},PolyhedralCone{T},Int}[])

Base.length(P::ParametricCombinationOfCones) = length(P.cones)
Base.isempty(P::ParametricCombinationOfCones) = isempty(P.cones)

_guard_string(e) = string(e isa Symbolic ? e.val : e)
function Base.show(io::IO, P::ParametricCombinationOfCones{T}) where {T}
    println(io, "ParametricCombinationOfCones{$(T)}: ")
    for (guards, cone, count) in P.cones
        conds = isempty(guards) ? "always" :
            join(["$(_guard_string(e)) $(nonneg ? "≥" : "<") 0" for (e, nonneg) in guards], ", ")
        println(io, "\t$(summary(cone)) x $(count) if $(conds)")
    end
end

# add `count` copies of `cone` under `guards`, merging with an equal cone under the same guards
# as `CombinationOfCones` does (the same sign adds, the opposite sign cancels)
function _add!(P::ParametricCombinationOfCones{T}, guards::Vector{Pair{T,Bool}},
               cone::PolyhedralCone{T}, count::Int) where {T}
    for (i, (g, c, k)) in enumerate(P.cones)
        if g == guards && c == cone
            k2 = c.sign == cone.sign ? k + count : k - count
            if k2 == 0
                deleteat!(P.cones, i)
            else
                P.cones[i] = k2 > 0 ? (g, c, k2) : (g, cone, -k2)
            end
            return P
        end
    end
    push!(P.cones, (guards, cone, count))
    return P
end

_issymbolic_entry(x) = false
_issymbolic_entry(x::Symbolic) = issymbolic(x)

# the apex entries in the affine normal form of alcyon.Arithmetic (constant entries become numbers,
# equal entries `==`), so that the guards are recognized and cones merge
_simplify_entry(x) = x
_simplify_entry(x::Symbolic) = affine_simplify(x)
_simplify_apex(cone::PolyhedralCone{T}) where {T} =
    PolyhedralCone{T}(cone.rays, T[_simplify_entry(x) for x in cone.apex], cone.openness, cone.sign)

# the sign of the symbolic entry `a` known from `guards`: `a => s` decides it, and so does
# `-a < 0` (then a > 0); `nothing` when undecided
function _known_sign(a, guards)
    for (e, nonneg) in guards
        e == a && return nonneg
    end
    na = _simplify_entry(-a)
    for (e, nonneg) in guards
        e == na && !nonneg && return true
    end
    return nothing
end

"""
    consistent_guards(guards) -> Bool

Whether the guards `e => nonneg` (`e ≥ 0` when `nonneg`, `e < 0` otherwise; `e` affine
`Symbolic` values in the parameters, as in a [`ParametricCombinationOfCones`](@ref)) have a common
rational solution: the guards as a linear system in the parameters
(`alcyon.Arithmetic.affine_form`), decided by [`fourier_motzkin_feasible`](@ref). `false` means
that no values of the parameters satisfy them (integer values neither). Undecided cases (a
non-affine guard, or more than 5000 rows in an elimination step) give `true`, the safe answer
for the elimination: a branch is kept, never wrongly dropped. (2026, Zafeirakis
Zafeirakopoulos)
"""
function consistent_guards(guards)
    isempty(guards) && return true
    forms = [affine_form(e) for (e, _) in guards]
    any(isnothing, forms) && return true
    params = sort!(collect(union(Set{Symbol}(), (keys(f[1]) for f in forms)...)))
    # e = a·p + c: e ≥ 0 is a·p ≥ -c; e < 0 is -a·p > c
    sgn = [nonneg ? 1 : -1 for (_, nonneg) in guards]
    A = Rational{BigInt}[sgn[i] * get(forms[i][1], s, 0) for i in eachindex(guards), s in params]
    b = Rational{BigInt}[sgn[i] == 1 ? -forms[i][2] : forms[i][2] for i in eachindex(guards)]
    strict = Bool[!nonneg for (_, nonneg) in guards]
    r = fourier_motzkin_feasible(A, b; strict, maxrows = 5_000)
    return r === nothing ? true : r
end

# the branches of an elimination step on the symbolic entry `a` under `guards`: both, guarded by
# `a ≥ 0` and `a < 0`, when both are consistent with the guards (consistent_guards); the
# consistent one alone, without a new guard (the guards imply it), otherwise
function _consistent_branches(a::T, guards::Vector{Pair{T,Bool}}) where {T}
    gp = vcat(guards, Pair{T,Bool}(a, true))
    gn = vcat(guards, Pair{T,Bool}(a, false))
    fp = consistent_guards(gp)
    fn = consistent_guards(gn)
    return fp && fn ? [(true, gp), (false, gn)] :
           fp ? [(true, guards)] :
           fn ? [(false, guards)] : Tuple{Bool,Vector{Pair{T,Bool}}}[]
end

"""
    parametric_eliminate_coordinates(cone, k) -> ParametricCombinationOfCones

Eliminate the last `k` coordinates of `cone`, as [`EliminateCoordinates`](@ref), when the
apex entries of these coordinates may be symbolic (`Symbolic` values with symbols, e.g. the MacMahon
lifting of `A x ≥ b` with a symbolic `b`). An elimination step needs the sign of the last apex
entry: when it is symbolic and not decided by the guards of the cone, both branches are kept,
guarded by `entry ≥ 0` and `entry < 0`. The conditions are checked for consistency
([`consistent_guards`](@ref): Fourier–Motzkin, exact over the rationals): a branch whose guards no values
satisfy is dropped, and a condition implied by the guards decides the branch without a new
guard. So every guard set of the result is satisfiable (over the rationals; an affine guard
set may still have no integer solution). The rays must be numeric.
"""
function parametric_eliminate_coordinates(cone::PolyhedralCone{T}, k::Int) where {T}
    cite("DBLP:journals/corr/BreuerZ15")   # Polyhedral Omega: the elimination of the λ coordinates
    P = ParametricCombinationOfCones{T}()
    _add!(P, Pair{T,Bool}[], _simplify_apex(cone), 1)
    for _ in 1:k
        Q = ParametricCombinationOfCones{T}()
        for (guards, c, count) in P.cones
            a = c.apex[end]
            known = _issymbolic_entry(a) ? _known_sign(a, guards) : !(a < 0)
            branches = known !== nothing ? [(known, guards)] : _consistent_branches(a, guards)
            for (nonneg, g) in branches
                for (c2, count2) in _eliminate_last(c, nonneg).cones
                    _add!(Q, g, _simplify_apex(c2), count * count2)
                end
            end
        end
        P = Q
    end
    return P
end

# =============================================================================================
# Lattice points of the fundamental parallelepiped
# from İsmail Tapan's Polyhedral Omega implementation, src/EnumerateFundamentalParallelepiped.jl
# (identical in its Symbolics.jl version apart from comments); uses the vendored SmithNormalForm (alcyon.LinearAlgebra.SmithNormalForm,
# src/LinearAlgebra/SmithNormalForm, SmithNormalForm.jl by Art)
# =============================================================================================

"""
    EnumerateFundamentalParallelepiped(cone) -> Vector{Vector{Int}}

The lattice points of the fundamental parallelepiped of a simplicial cone, translated by the
apex and respecting the openness: `{apex + Σ λ_j rays[j] : 0 ≤ λ_j < 1}` (with `0 < λ_j ≤ 1` on
open rays). Their number is the index of the lattice spanned by the rays. The result is
cached in `cone.FP` and its size in `cone.det`. A cone with `Symbolic` entries (numeric ones)
is converted to `PolyhedralCone{Number}` first.
"""
function EnumerateFundamentalParallelepiped(cone::PolyhedralCone)
    return EnumerateFundamentalParallelepiped(PolyhedralCone{Number}(cone.rays, cone.apex, cone.openness, cone.sign))
end

function EnumerateFundamentalParallelepiped(cone::PolyhedralCone{T}) where {T<:Number}
    cite("DBLP:journals/corr/BreuerZ15")   # Polyhedral Omega: the fundamental parallelepiped
    cite("DBLP:journals/cca/AyyildizDTZ24")   # its Julia implementation
    cone.FP === nothing || return cone.FP     # consolidation step 1: cached
    vrep = Matrix{Int}(vrep_matrix(cone))
    # println("VREP:", vrep)
    SMFRes = SmithNormalForm.smith(vrep)
    S = SmithNormalForm.diagm(SMFRes)
    Uinv = SMFRes.Sinv
    Winv = SMFRes.Tinv
    # println("S: ", S)
    # println("Uinv: ", Uinv)
    # println("Winv: ", Winv)
    dimension = size(vrep, 2) # num of rows
    ambientDimension = size(vrep, 1) # num of cols

    diagonals = Int64[]
    for i in 1:dimension
        if (i <= size(S, 1) && i <= size(S, 2))
            push!(diagonals, S[i, i])
        end
    end
    # println("diagonals: ", diagonals)

    lastDiagonal = diagonals[end]

    # sprime = [Integer(sk / si) for si in s]
    sprimeDiagonals = Int64[]
    for d in diagonals
        push!(sprimeDiagonals, Int64(lastDiagonal // d))
    end
    # println("Prime diagonals: ", sprimeDiagonals)
    sprime = diagm(sprimeDiagonals)

    # qhat = Uinv * q
    apex = cone.apex
    # println("q: ", apex, "\nV: ", vrep)

    # println("uinv: ", Uinv)

    qhat = Uinv * apex
    # println("qhat: ", qhat)

    # Wprime
    Wprime = Winv * sprime
    # println("wprime: ", Wprime)

    # qtrans
    qtrans = [sum([-Wprime[j, i] * qhat[i] for i = 1:dimension]) for j = 1:dimension]
    # println("qtrans: ", qtrans)

    #qfrac
    qfrac = [qtrans[i] - floor(Int, qtrans[i]) for i = 1:dimension]
    # println("qfrac: ", qfrac)

    #qint
    qint = [floor(Int, qi) for qi in qtrans]
    # println("qint: ", qint)



    #qsummand
    qsummand = [Int64(qi) for qi in (lastDiagonal * apex + vrep * qfrac)]
    #println("qsummand", qsummand)

    #openness
    # consolidation step 1: fixed, `: 0` (an Int) made `inner == 0 && openness[j]` throw a
    # TypeError whenever the apex is not a lattice point of the cone's lattice (qfrac != 0)
    openness = [(qfrac[j] == 0 ? cone.openness[j] : false) for j in 1:dimension]
    #println("openness: ", openness)

    #bigP
    #res1 = [[1:1:diagonals[i];] for i= 1:dimension]
    #println("res1: ", res1)

    # CartesianProduct( *[xrange(s[i]) for i in 1:k] )
    L = Vector{Int}[]

    # (2026: Base's Iterators.product, the same tuples in the same order; IterTools.product is deprecated)
    for v in Iterators.product([(0:diagonals[i]-1) for i in 1:dimension]...)
        innerRes = []
        j = 1
        for qj in qint
            inner = 0
            i = 1
            for vi in v
                inner += Wprime[j, i] * vi
                i += 1
            end
            inner += qj
            inner = mod(inner, lastDiagonal)

            if inner == 0 && openness[j]
                inner = lastDiagonal
            end
            append!(innerRes, inner)
            j += 1
        end
        # println("innerRes: : ", innerRes)

        outerRes = []
        for l in 1:ambientDimension
            outer = 0
            j = 1
            for innerResi in innerRes
                outer += vrep[l, j] * innerResi
                j += 1
            end
            append!(outerRes, outer) # outerRes is an integral vector
        end
        # println("outerRes: ", outerRes)
        # println("qsummand: ", qsummand)
        # println("zip: ", collect(zip(outerRes, qsummand)))
        # push!(L, tuple(collect( ((ai + bi) / lastDiagonal) for (ai,bi) in collect(zip(outerRes, qsummand)) )))
        push!(L, collect(Int64((ai + bi) // lastDiagonal) for (ai, bi) in collect(zip(outerRes, qsummand))))
    end
    cone.FP = L
    cone.det = length(L)
    return L
end

# =============================================================================================
# Rational generating function of a cone
# Consolidation step 4: `generating_function(cone)` returns an
# alcyon.Algebra.RationalGeneratingFunction (src/Algebra/rational_functions.jl), the one
# exact type of alcyon for sums of terms c x^a / Π (1 - x^b). The outputs of
# ComputeRationalFunction and ComputeRationalFunctionStr of İsmail Tapan's Polyhedral Omega
# implementation (and ComputeRationalFunction in given variables of its Symbolics.jl version)
# are conversions of it: to_fraction, expression_string, to_expression (the compatibility
# wrappers of those names were removed in 2026).
# =============================================================================================

_int_vector(v) = Int[Int(convert(Number, x)) for x in v]

"""
    generating_function(cone, fpp) -> RationalGeneratingFunction{Int}

The generating function `Σ_{p ∈ fpp} x^p / Π_j (1 - x^{rays[j]})` of the lattice points of a
simplicial cone, given its fundamental parallelepiped `fpp` (`EnumerateFundamentalParallelepiped`),
negated for a negative cone (`cone.sign == false`). `to_fraction` gives it as an AbstractAlgebra
fraction in `x1, …, xn` over QQ, `to_expression(gf, X)` in given variables (e.g. Symbolics.jl
variables) and `expression_string` as a string. From İsmail Tapan's Polyhedral Omega
implementation, src/ComputeRationalFunction.jl, as a RationalGeneratingFunction
(consolidation step 4).
"""
function generating_function(cone::PolyhedralCone{T}, parallelepipeds::Vector{Vector{Int}}) where {T<:Number}
    cite("DBLP:journals/corr/BreuerZ15")   # Polyhedral Omega: the rational function of a cone
    cite("DBLP:journals/cca/AyyildizDTZ24")   # its Julia implementation
    n = length(cone.apex)
    c = cone.sign ? 1 : -1
    den = Vector{Int}[_int_vector(ray.direction) for ray in cone.rays]
    t = RationalTerm{Int}(parallelepipeds, fill(c, length(parallelepipeds)), den)
    return RationalGeneratingFunction{Int}([t]; vars = default_variables(n))
end

_numeric_cone(cone::PolyhedralCone) =
    cone isa PolyhedralCone{<:Number} ? cone : PolyhedralCone{Number}(cone.rays, cone.apex, cone.openness, cone.sign)

"""
    generating_function(cone) -> RationalGeneratingFunction{Int}
    generating_function(cone; as_string = true) -> String
    generating_function(cone, X)

The rational generating function of the lattice points of a simplicial cone (of its
fundamental parallelepiped, `EnumerateFundamentalParallelepiped`). Consolidation step 1
(an AbstractAlgebra fraction); consolidation step 4: a `RationalGeneratingFunction` (use
`to_fraction` for the fraction); `as_string` gives its `expression_string`, `X` builds it in
the given variables.
"""
function generating_function(cone::PolyhedralCone; as_string::Bool = false)
    c = _numeric_cone(cone)
    gf = generating_function(c, EnumerateFundamentalParallelepiped(c))
    return as_string ? expression_string(gf) : gf
end
generating_function(cone::PolyhedralCone, X) = to_expression(generating_function(cone), X)

"""
    cone_generating_functions(combination) -> Vector of (cone, count, fpp, gf)

For each `cone => count` of a `CombinationOfCones` (or of a vector of such pairs): the cone
with numeric entries, its count, its fundamental parallelepiped
(`EnumerateFundamentalParallelepiped`) and its generating function. The signed sum of the
generating functions is [`generating_function`](@ref)`(combination)`; Polyhedral Omega also
returns the parallelepipeds. (concept-placement pass, 2026: the cone loop of the Polyhedral
Omega function of İsmail Tapan's implementation, of which alcyon had four copies)
"""
cone_generating_functions(combination::CombinationOfCones) = cone_generating_functions(combination.cones)
function cone_generating_functions(cones::AbstractVector)
    cite("DBLP:journals/corr/BreuerZ15"); cite("DBLP:journals/cca/AyyildizDTZ24")   # Polyhedral Omega and its implementation
    map(cones) do (cone, count)
        c = _numeric_cone(cone)
        fpp = EnumerateFundamentalParallelepiped(c)
        (cone = c, count = count, fpp = fpp, gf = generating_function(c, fpp))
    end
end

# the signed sum of the generating functions of `cone_generating_functions` (in `n` variables:
# the zero function keeps its variables)
function _signed_sum(items, n::Integer)
    gf = RationalGeneratingFunction{Int}(n)
    for it in items
        gf += it.count * it.gf
    end
    return gf
end

# the signed sum as a string (the `output = :string` of Polyhedral Omega): the
# `expression_string` of each cone, "(count*(...))" for a count other than 1, joined by " + "
# (from the Polyhedral Omega function of İsmail Tapan's implementation)
function _signed_sum_string(items)
    parts = String[]
    for it in items
        s = expression_string(it.gf)
        it.count != 1 && (s = "($(it.count)*($(s)))")
        push!(parts, s)
    end
    return join(parts, " + ")
end

"""
    generating_function(combination::CombinationOfCones; nvars = nothing, as_string = false)

The signed sum `Σ count · generating_function(cone)` of the cones of a combination (e.g. the
output of `EliminateCoordinates`), a `RationalGeneratingFunction` in `nvars` variables (by
default the ambient dimension of the cones; 0 for an empty combination), or its string with
`as_string` (the `expression_string`s of the cones, as the `output = :string` of Polyhedral
Omega). (consolidation step 4; `nvars` and `as_string` in the concept-placement pass)
"""
function generating_function(combination::CombinationOfCones; nvars::Union{Nothing,Integer} = nothing,
                             as_string::Bool = false)
    items = cone_generating_functions(combination)
    as_string && return _signed_sum_string(items)
    n = nvars !== nothing ? nvars :
        isempty(combination.cones) ? 0 : ambient_dimension(first(combination.cones[1]))
    return _signed_sum(items, n)
end

# =============================================================================================
# Evaluation / substitution of symbolic entries
# from İsmail Tapan's Polyhedral Omega implementation, src/SubstituteUtils.jl, and its
# Symbolics.jl version, src/SymbolicUtils.jl
# (merged: the entry substitution is the extensible function `substitute_entry`, with methods
# for alcyon's `Symbolic` values (`Value` until 2026) and for Symbolics.jl's `Num`)
# =============================================================================================

"the value of one cone entry after the substitution `subs` (entries without symbols: unchanged)"
substitute_entry(x, subs) = x
substitute_entry(x::Symbolic, subs) = evaluate(substitute(x, subs))
# from packages/LinearAlgebra/POGASymbolic/SymbolicUtils.jl (concept-placement pass, 2026),
# original author İsmail Tapan, the Symbolics.jl version of his Polyhedral Omega
# implementation, src/SymbolicUtils.jl
substitute_entry(x::Symbolics.Num, subs) = Symbolics.value(Symbolics.substitute(x, subs))

_substituted_eltype(::Type{T}) where {T} = T
_substituted_eltype(::Type{<:Symbolic}) = Number

substitute_vector(vector::AbstractVector, subs, ::Type{S}) where {S} = S[substitute_entry(x, subs) for x in vector]

function substitute_ray(ray::Ray{T}, subs) where {T}
    S = _substituted_eltype(T)
    return Ray{S}(substitute_vector(ray.direction, subs, S), substitute_vector(ray.apex, subs, S))
end

"""
    substitute_cone(cone, subs)

The cone with the symbols of its entries replaced by `subs` (a Dict `symbol => value`). A
`PolyhedralCone{<:Symbolic}` becomes a `PolyhedralCone{Number}`; the rays are put back in
canonical form.
"""
function substitute_cone(cone::PolyhedralCone{T}, subs) where {T}
    S = _substituted_eltype(T)
    return PolyhedralCone{S}(
        [substitute_ray(r, subs) for r in cone.rays],
        substitute_vector(cone.apex, subs, S),
        cone.openness,
        cone.sign,
    )
end

Arithmetic.substitute(cone::PolyhedralCone, subs) = substitute_cone(cone, subs)

"""
    substitute_combination(P::ParametricCombinationOfCones, subs) -> CombinationOfCones

The combination of cones of `P` for the values `subs` of the parameters (a Dict
`symbol => value`, with a value for every symbol of the guards and the apexes): the cones whose
guards hold, with their entries substituted (`substitute_cone`; no cancellation between them,
each keeps its count). It is the combination that [`EliminateCoordinates`](@ref) gives on the
cone with these values. (2026, Zafeirakis Zafeirakopoulos)
"""
function substitute_combination(P::ParametricCombinationOfCones{T}, subs) where {T}
    S = _substituted_eltype(T)
    pairs = Pair{PolyhedralCone{S},Int}[]
    for (guards, cone, count) in P.cones
        all(g -> _guard_holds(g, subs), guards) || continue
        push!(pairs, substitute_cone(cone, subs) => count)
    end
    return CombinationOfCones(pairs)
end

function _guard_holds((e, nonneg)::Pair, subs)
    v = substitute_entry(e, subs)
    v isa Number || throw(ArgumentError("the guard $(_guard_string(e)) has symbols without a value"))
    return nonneg ? v >= 0 : v < 0
end

Arithmetic.substitute(P::ParametricCombinationOfCones, subs) = substitute_combination(P, subs)

# =============================================================================================
# Containment (consolidation step 3); the conversions between cones and polyhedra,
# Polyhedron(cone) and PolyhedralCone(P::Polyhedron), are in polyhedra.jl
# =============================================================================================

"""
    x in cone

Whether the point `x` lies in the cone. Closed cones are tested with the Polyhedra.jl backend
(`x in Polyhedron(cone)`); half-open cones must be full-dimensional and simplicial (exact
coordinates λ = V⁻¹ (x - apex): λ_j ≥ 0, and λ_j > 0 for the open rays).
"""
function Base.in(x::AbstractVector, cone::PolyhedralCone)
    length(x) == ambient_dimension(cone) ||
        throw(DimensionMismatch("point of length $(length(x)) in a cone of R^$(ambient_dimension(cone))"))
    any(cone.openness) || return x in Polyhedron(cone)
    issimplicial(cone) && isfulldimensional(cone) || throw(ArgumentError(
        "containment in a half-open cone is only implemented for full-dimensional simplicial cones"))
    λ = inv(_exact_matrix(vrep_matrix(cone))) * (_exact.(x) - _exact.(cone.apex))
    return all(j -> cone.openness[j] ? λ[j] > 0 : λ[j] >= 0, eachindex(λ))
end

# =============================================================================================
# Cones given as Polyhedra.jl polyhedra: helpers from MinkowskiDecomposition (İsmail Tapan),
# src/Helpers.jl. Used by the chamber complex (chamber_complex.jl). The general versions for alcyon's
# types are `facets`, `issubset` and `==` in polyhedra.jl.
# From src/Geometry/polyhedra_backend.jl (which is src/Helpers.jl, moved with git mv in
# consolidation step 3; concept-placement pass, 2026), original author İsmail Tapan.
# =============================================================================================

function SelectPointInsideCone(rs::Vector{Polyhedra.Ray{T,AT}}) where {T,AT}
    rayCount = size(rs, 1)
    if rayCount < 2
        return rs[1].a
    end
    largestNorm = max(map(r -> norm(r.a), rs)...)
    sum = rs[1].a
    for i = 2:rayCount
        ray = rs[i].a
        rayNorm = norm(ray)
        scale = floor(Int, largestNorm / rayNorm)
        if scale < 1
            @warn "Scale < 1: $scale"
            scale = 1
        end
        sum += scale * ray
    end
    return sum
end

function SelectPointInsideCone(cone::Polyhedra.Polyhedron)
    return SelectPointInsideCone(collect(Polyhedra.rays(cone)))
end

function GetFacetsOfCone(cone::Polyhedra.Polyhedron)
    Polyhedra.removehredundancy!(cone)
    facets = Polyhedra.HyperPlane[]
    for halfspace in Polyhedra.halfspaces(cone)
        push!(facets, Polyhedra.HyperPlane(halfspace.a, halfspace.β))
    end
    return facets
end

function GetFacetNormalsOfCone(cone::Polyhedra.Polyhedron)
    Polyhedra.removehredundancy!(cone)
    normals = Vector[]
    for halfspace in Polyhedra.halfspaces(cone)
        push!(normals, halfspace.a)
    end
    return normals
end

function CompareCones(c1::Polyhedra.Polyhedron, c2::Polyhedra.Polyhedron)
    pc1 = collect(Polyhedra.points(c1))
    pc2 = collect(Polyhedra.points(c2))
    if size(pc1, 1) != size(pc2, 1)
        return false
    end
    for i in eachindex(pc1)
        if pc1[i] != pc2[i]
            return false
        end
    end
    lc1 = collect(Polyhedra.lines(c1))
    lc2 = collect(Polyhedra.lines(c2))
    if size(lc1, 1) != size(lc2, 1)
        return false
    end
    for i in eachindex(lc1)
        if lc1[i] != lc2[i]
            return false
        end
    end
    rc1 = collect(Polyhedra.rays(c1))
    rc2 = collect(Polyhedra.rays(c2))
    if size(rc1, 1) != size(rc2, 1)
        return false
    end
    for i in eachindex(rc1)
        if rc1[i] != rc2[i]
            return false
        end
    end
    return true
end


function IsInsideAnotherCone(inner::Polyhedra.Polyhedron, outer::Polyhedra.Polyhedron)
    inside = true
    for r in Polyhedra.rays(inner)
        if !Polyhedra.in(r, outer)
            inside = false
        end
    end
    return inside
end

function IsInsideAnotherCone2(inner::Polyhedra.Polyhedron, outer::Polyhedra.Polyhedron)
    inside = true
    for hs in Polyhedra.allhalfspaces(outer)
        if !Polyhedra.issubset(inner, hs)
            inside = false
        end
    end
    return inside
end

function RaysOfFacets(cone)
    coneFacets = GetFacetsOfCone(cone)
    coneRays = collect(Polyhedra.rays(cone))
    M = Matrix{Bool}(undef, size(coneFacets, 1), size(coneRays, 1))
    for f_i in eachindex(coneFacets)
        for r_i in eachindex(coneRays)
            if Polyhedra.in(coneRays[r_i], coneFacets[f_i])
                M[f_i, r_i] = true
            else
                M[f_i, r_i] = false
            end
        end
    end
    return M
end

# =============================================================================================
# Polyhedra.jl polyhedra: generic helpers of XLVII-47's algorithms (the chamber complex by
# basis cones, chamber_complex.jl; the type cones by the normal fan and by the chamber,
# type_cones.jl).
# From packages/Geometry/minkowski_alternatives.jl (clean-up of 2026, where they were the
# `_xlvii_` helpers of the port off Oscar; folded into the concept files in the same clean-up),
# original author XLVII-47 (alcyon-lab branch minkDecomp, ChamberComplex.jl: issubseth,
# issubsetv and their Base.issubset method, now private and without type piracy).
# =============================================================================================

# a basis of the null space of M (exact for exact entries), as Rational{BigInt} vectors
_nullspace_basis(M::AbstractMatrix) =
    [Rational{BigInt}.(c) for c in eachcol(nullspacex(M)) if any(!iszero, c)]

# the subspace ker(Aᵀ) ⊆ R^m (the left kernel of A) as a Polyhedra.jl polyhedron (lines only)
function _left_kernel_polyhedron(A::AbstractMatrix, lib::Polyhedra.Library)
    m = size(A, 1)
    K = _nullspace_basis(collect(transpose(A)))
    isempty(K) && return Polyhedra.polyhedron(Polyhedra.vrep([zeros(Rational{BigInt}, m)]), lib)
    return Polyhedra.polyhedron(Polyhedra.vrep([Polyhedra.Line(k) for k in K]), lib)
end

# R^m as a Polyhedra.jl polyhedron (no inequalities)
_polyhedra_whole_space(m::Int, lib::Polyhedra.Library) =
    Polyhedra.polyhedron(Polyhedra.hrep(zeros(Rational{BigInt}, 0, m), Rational{BigInt}[]), lib)

# b in the Polyhedra.jl polyhedron p, with b converted to the coefficient type of p (Polyhedra's
# exact membership test needs one coefficient type)
_polyhedra_in(b::AbstractVector, p::Polyhedra.Polyhedron) =
    Polyhedra.in(convert(Vector{Polyhedra.coefficient_type(p)}, b), p)

# issubseth / issubsetv of XLVII-47 (they were Base.issubset methods on Polyhedra.jl types):
# p ⊆ q by the H-representation of q, or by the V-representation of p
_polyhedron_issubset_h(p, h) = all(el -> issubset(p, el), Polyhedra.hyperplanes(h)) &&
                               all(el -> issubset(p, el), Polyhedra.halfspaces(h))
_polyhedron_issubset_v(v, q) = all(el -> el in q, Polyhedra.lines(v)) &&
                               all(el -> el in q, Polyhedra.rays(v)) && all(el -> el in q, points(v))
function _polyhedron_issubset(p::Polyhedra.Polyhedron, q::Polyhedra.Polyhedron)
    # H-representation first (as XLVII-47 did), unless only p's V-representation is known
    if Polyhedra.hrepiscomputed(q) || !Polyhedra.vrepiscomputed(p)
        return _polyhedron_issubset_h(p, Polyhedra.hrep(q))
    else
        return _polyhedron_issubset_v(Polyhedra.vrep(p), q)
    end
end
