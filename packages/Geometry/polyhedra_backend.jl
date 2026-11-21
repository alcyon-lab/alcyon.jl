# The Polyhedra.jl backend of alcyon's polyhedra (Polyhedron, Polytope, PolyhedralCone):
# default library, coefficient types, conversion of H/V-representations to and from
# Polyhedra.jl objects, and helpers on Polyhedra.jl cones.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin:
#  - İsmail Tapan, MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition,
#    GPL-3.0, see packages/Geometry/MinkowskiDecomposition/LICENSE): src/Helpers.jl (this file
#    is that one, moved with git mv: the helpers on Polyhedra.jl cones at the end of the file,
#    unchanged apart from qualified Polyhedra.jl names), and `DefaultLib`,
#    `BuildPolyhedraPolytope`, `BuildHyperPlanesAndHalfSpaces` from
#    src/MinkowskiDecompositionPolyhedra.jl (the last two via minkowski_decomposition.jl, moved
#    here in the concept-placement pass, 2026).
#  - Consolidation step 3 (2026): the backend interface (everything above the helpers).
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

# =============================================================================================
# Helpers on Polyhedra.jl cones, from MinkowskiDecomposition (İsmail Tapan), src/Helpers.jl.
# Used by the chamber complex (chamber_complex.jl). The general versions for alcyon's types
# are `facets`, `issubset` and `==` in polyhedra.jl.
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
