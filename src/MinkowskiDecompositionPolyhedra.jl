module MinkowskiDecompositionPolyhedra

using Polyhedra
using CDDLib
using Logging
using AbstractAlgebra


"""
    BuildPolyhedraPolytope(A::Polyhedra.Matrix{Int}, b::Polyhedra.Vector{Rational})

Build Polytope P from inequality system ``Ax <= b``, ``P = {x ∈ R^d : Ax ≤ b}``

# Arguments
- `A::Polyhedra.Matrix{Int}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{Rational}`: ``b ∈ R^m``
"""
function BuildPolyhedraPolytope(A::Polyhedra.Matrix{Int}, b::Polyhedra.Vector{Rational})
    m, d = size(A)
    halfspaces = Array{HalfSpace}(undef, m)
    for i = 1:m
        halfspaces[i] = HalfSpace(A[i, :], b[i])
    end
    return Polyhedra.polyhedron(intersect(halfspaces...), CDDLib.Library(:exact))
end

"""
    BuildHyperPlanesAndHalfSpaces(A::Polyhedra.Matrix{Int}, b::Polyhedra.Vector{Rational})

Build hyperplanes where ``a_i = b`` and halfspaces where ``a_i <= b`` from A and b

# Arguments
- `A::Polyhedra.Matrix{Int}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{Rational}`: ``b ∈ R^m``
"""
function BuildHyperPlanesAndHalfSpaces(A::Polyhedra.Matrix{Int}, b::Polyhedra.Vector{Rational})
    m = size(b, 1)
    halfspaces = Array{HalfSpace}(undef, m) # H^-
    hyperplanes = Array{HyperPlane}(undef, m) # H
    for i = 1:m
        halfspaces[i] = HalfSpace(A[i, :], b[i])
        hyperplanes[i] = HyperPlane(A[i, :], b[i])
    end
    return hyperplanes, halfspaces
end

"""
    GetRaysOfKernel(At::Polyhedra.Matrix{Int})

Get rays of ker(A)

# Arguments
- `At::Polyhedra.Matrix{Int}`: ``A ∈ Z^{d×m}`` a matrix whose row vectors ``a_i ∈ Z^m``
"""
function GetRaysOfKernel(At::Polyhedra.Matrix{Int})
    m, d = size(At)
    R, x = PolynomialRing(QQ, "x")
    S = MatrixSpace(R, m, d)
    _A = S()
    _A[1:m, 1:d] = At[1:m, 1:d]
    _kl, _k = kernel(_A)
    _km, _kd = size(_k)
    k = Polyhedra.Matrix{Rational}(undef, _km, _kd)
    k[1:_km, 1:_kd] .= map((x) -> constant_coefficient(x), _k)
    rays = convert(Array{Array{Rational}}, collect(eachcol(k)))
    return rays
end

"""
    BuildOrthantCone(dim::Int)

Build orthant cone in given dimension

# Arguments
- `dim::Int`: dimension of desired cone
"""
function BuildOrthantCone(dim::Int)
    cones = Polyhedra.Array{Polyhedra.Array}(undef, dim)
    for i = 1:dim
        cone = convert(Polyhedra.Array{Rational}, zeros(dim))
        cone[i] = 1
        cones[i] = cone
    end
    return Polyhedra.polyhedron(conichull(cones...), CDDLib.Library(:exact))
end

"""
    BuildUACone(A::Polyhedra.Matrix{Int})

Build U(A) cone that is explained in the paper from ``A ∈ Z^{d×m}``

# Arguments
- `A::Polyhedra.Matrix{Int}`: ``A ∈ Z^{m×d}``
"""
function BuildUACone(A::Polyhedra.Matrix{Int})
    m = size(A, 1)
    orthantCone = BuildOrthantCone(m)
    kr = GetRaysOfKernel(collect(transpose(A)))
    krCone = Polyhedra.polyhedron(conichull(kr...), CDDLib.Library(:exact))
    return krCone ∩ orthantCone
end


"""
    GetAllFacesOfPolytope(polytope::CDDLib.Polyhedron{Rational{BigInt}})

Get all faces of given polytope.
The result list is ordered by dimension of the faces (vertices, edges, ..., facets)

```
Note: it only returns 0 dimensional faces for now, it should be enough for the algorithm to work
```

# Arguments
- `polytope::CDDLib.Polyhedron{Rational{BigInt}}`: Polytope
"""
function GetAllFacesOfPolytope(polytope::CDDLib.Polyhedron{Rational{BigInt}})
    return Polyhedra.points(polytope)
end

"""
    MinkowskiSummandsPolyhedra(A::Polyhedra.Matrix{Int}, b::Polyhedra.Vector{Rational})

Compute all Minkowski Decompositions of a given, integral d-dimensional polytope ``P = {x ∈ R^d : Ax ≤ b}``

# Arguments
- `A::Polyhedra.Matrix{Int}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{Rational}`: ``b ∈ R^m``
"""
function MinkowskiSummandsPolyhedra(A::Polyhedra.Matrix{Int}, b::Polyhedra.Vector{Rational})
    @assert (size(A, 1) == size(b, 1)) "Wrong Usage"
    m = size(A, 1)
    dim = size(A, 2)
    @info "Dim: $dim, m: $m"
    # Hᵢ⁻ <- {x ∈ R : aᵢx ≤ bᵢ}
    # Hᵢ <- {x ∈ R : aᵢx = bᵢ}
    H, H_ = BuildHalfSpacesAndHyperPlanes(A, b)
    # R <- rays of ker(Aᵀ) ∩ ℝᵐ₊
    # U(A) <- {x ∈ ℝᵐ : rᵀx >= 0 for r ∈ R}
    UA = BuildUACone(A)
    # TODO
    polytope = BuildPolyhedraPolytope(A, b)
    faces = GetAllFacesOfPolytope(polytope)
    return UA
end

end