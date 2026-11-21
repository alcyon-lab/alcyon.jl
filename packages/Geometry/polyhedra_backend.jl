# The Polyhedra.jl backend of alcyon's polyhedra (Polyhedron, Polytope, PolyhedralCone):
# default library, coefficient types, conversion of H/V-representations to and from
# Polyhedra.jl objects. (The helpers on Polyhedra.jl cones that were here are in cones.jl since
# the concept-placement pass.)
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin:
#  - İsmail Tapan, MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition,
#    GPL-3.0, see packages/Geometry/MinkowskiDecomposition/LICENSE): src/Helpers.jl (this file
#    is that one, moved with git mv; its helpers on Polyhedra.jl cones, which were at the end of
#    the file, are in cones.jl since the concept-placement pass), and `DefaultLib`,
#    `BuildPolyhedraPolytope`, `BuildHyperPlanesAndHalfSpaces` from
#    src/MinkowskiDecompositionPolyhedra.jl (the last two via minkowski_decomposition.jl, moved
#    here in the concept-placement pass, 2026).
#  - Consolidation step 3 (2026): the backend interface.
#
# Design. alcyon's own types store the H- and V-data as plain Julia matrices / vectors with
# coefficients of type T (Rational{BigInt} for exact input, Float64 for floating-point input).
# Every conversion (H -> V, V -> H, redundancy removal, Minkowski sums) is delegated to a
# Polyhedra.jl polyhedron built with a selectable library `lib` (CDDLib.Library(:exact) by
# default, as in MinkowskiDecomposition; any Polyhedra.Library works, e.g.
# CDDLib.Library(:float) or LRSLib.Library()). The Polyhedra.jl object is cached in the alcyon
# object (`backend(P)`).

"""
    DefaultLib = CDDLib.Library(:exact)

Default backend library for Polyhedra.jl: exact arithmetic with cdd. Used by `Polyhedron`,
`Polytope`, the cone conversions and the Minkowski decomposition when no library is given.

From MinkowskiDecomposition (İsmail Tapan), src/MinkowskiDecompositionPolyhedra.jl (there a
non-constant global).
"""
const DefaultLib = CDDLib.Library(:exact)

# ---------------------------------------------------------------------------------------------
# coefficient types and comparisons (consolidation step 3)

# exact input is stored over Rational{BigInt} (what CDDLib(:exact) computes with), floats as
# Float64. `_coefftype(data...)` is the coefficient type for the given numbers / arrays.
function _coefftype(T::Type)
    T === Union{} && return Rational{BigInt}            # no data
    T <: Union{Integer,Rational} && return Rational{BigInt}
    T <: Real && return Float64
    throw(ArgumentError("polyhedra need real (numeric) coefficients, got $(T)"))
end
_numtype(x::Number) = typeof(x)
_numtype(::Nothing) = Union{}
_numtype(x::AbstractArray) = eltype(x) <: Number ? eltype(x) :
    (isempty(x) ? Union{} : mapreduce(_numtype, promote_type, x))
_numtype(x::Tuple) = isempty(x) ? Union{} : mapreduce(_numtype, promote_type, x)
_coefftype(data...) = _coefftype(_numtype(data))

_tol(::Type{<:AbstractFloat}) = 1e-9
_leq(x::Real, y::Real) = x <= y
_leq(x::AbstractFloat, y::Real) = x <= y + _tol(typeof(x)) * max(1, abs(y))
_eq(x::Real, y::Real) = x == y
_eq(x::AbstractFloat, y::Real) = abs(x - y) <= _tol(typeof(x)) * max(1, abs(y))
_iszerovec(v) = all(x -> _eq(x, zero(x)), v)

# list of vectors <-> matrix with one vector per row
_rows(vs::AbstractVector, n::Int, ::Type{T}) where {T} =
    isempty(vs) ? zeros(T, 0, n) : Matrix{T}(permutedims(reduce(hcat, [Vector{T}(v) for v in vs])))
_vectors(M::AbstractMatrix, ::Type{T}) where {T} = [Vector{T}(M[i, :]) for i in 1:size(M, 1)]

# ---------------------------------------------------------------------------------------------
# Polyhedra.jl representations

# H-representation {x : A x ≤ b, C x = d} as a Polyhedra.jl representation
function _backend_hrep(A::AbstractMatrix{T}, b::AbstractVector{T}, C::AbstractMatrix{T}, d::AbstractVector{T}) where {T}
    k = size(C, 1)
    return Polyhedra.hrep(vcat(C, A), vcat(d, b), BitSet(1:k))
end

# V-representation conv(V) + cone(R) + span(L) as a Polyhedra.jl representation
function _backend_vrep(V::AbstractMatrix{T}, R::AbstractMatrix{T}, L::AbstractMatrix{T}) where {T}
    r = size(R, 1)
    return Polyhedra.vrep(V, vcat(R, L), BitSet(r+1:r+size(L, 1)))
end

# the irredundant H-representation of a Polyhedra.jl polyhedron: (A, b, C, d) over T
function _read_hrep(p::Polyhedra.Polyhedron, ::Type{T}, n::Int) where {T}
    Polyhedra.removehredundancy!(p)
    hs = collect(Polyhedra.halfspaces(p))
    hp = collect(Polyhedra.hyperplanes(p))
    A = _rows([h.a for h in hs], n, T); b = T[h.β for h in hs]
    C = _rows([h.a for h in hp], n, T); d = T[h.β for h in hp]
    return A, b, C, d
end

# the irredundant V-representation of a Polyhedra.jl polyhedron: (vertices, rays, lines) over T
function _read_vrep(p::Polyhedra.Polyhedron, ::Type{T}) where {T}
    Polyhedra.removevredundancy!(p)
    V = [Vector{T}(x) for x in Polyhedra.points(p)]
    R = [Vector{T}(Polyhedra.coord(r)) for r in Polyhedra.rays(p)]
    L = [Vector{T}(Polyhedra.coord(l)) for l in Polyhedra.lines(p)]
    return V, R, L
end

# Polyhedra.jl polyhedra from an H-representation A x ≤ b with mixed coefficient types (the
# helpers of the MinkowskiDecomposition algorithms; `_backend_hrep` above needs one type T)

# from packages/Geometry/minkowski_decomposition.jl (concept-placement pass, 2026), original
# author İsmail Tapan (MinkowskiDecomposition, src/MinkowskiDecompositionPolyhedra.jl)
"""
    BuildPolyhedraPolytope(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, [lib::Polyhedra.Library=DefaultLib])

Build Polytope P from inequality system ``Ax <= b``, ``P = {x ∈ R^d : Ax ≤ b}``

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{Rational}`: ``b ∈ R^m``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl
"""
function BuildPolyhedraPolytope(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, lib::Polyhedra.Library=DefaultLib)
    m, d = size(A)
    halfspaces = Array{HalfSpace}(undef, m)
    for i = 1:m
        halfspaces[i] = HalfSpace(A[i, :], b[i])
    end
    return Polyhedra.polyhedron(intersect(halfspaces...), lib)
end

# from packages/Geometry/minkowski_decomposition.jl (concept-placement pass, 2026), original
# author İsmail Tapan (MinkowskiDecomposition, src/MinkowskiDecompositionPolyhedra.jl)
"""
    BuildHyperPlanesAndHalfSpaces(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real})

Build hyperplanes where ``a_i = b`` and halfspaces where ``a_i <= b`` from A and b

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{<:Real}`: ``b ∈ R^m``
"""
function BuildHyperPlanesAndHalfSpaces(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real})
    m = size(b, 1)
    halfspaces = Array{HalfSpace}(undef, m) # H^-
    hyperplanes = Array{HyperPlane}(undef, m) # H
    for i = 1:m
        halfspaces[i] = HalfSpace(A[i, :], b[i])
        hyperplanes[i] = HyperPlane(A[i, :], b[i])
    end
    return hyperplanes, halfspaces
end

# The helpers on cones given as Polyhedra.jl polyhedra (SelectPointInsideCone,
# GetFacetsOfCone, GetFacetNormalsOfCone, CompareCones, IsInsideAnotherCone(2), RaysOfFacets;
# MinkowskiDecomposition's src/Helpers.jl, which was this file) are in cones.jl since the
# concept-placement pass.
