# Type cones: cones in the space R^m of right-hand sides b of A x ≤ b. U(A) (`BuildUACone`),
# the cone of the b for which A x ≤ b is feasible, and the type cone U(A)_b (`BuildUAb`) of the
# polytope P = {x : A x ≤ b}, the cone of the b' giving polytopes with the normal fan of P (its
# rays give the Minkowski summands of P); `BuildCleanUAb`, the type cone without the rays that
# only produce translations. The shared object of the two algorithms of MinkowskiDecomposition:
# the Minkowski decomposition (minkowski_decomposition.jl) and the chamber complex, the common
# refinement of the type cones (chamber_complex.jl). The cones are Polyhedra.jl polyhedra built
# with the library `lib` (default DefaultLib).
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin:
#  - İsmail Tapan, MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition,
#    GPL-3.0: this file is distributed under the GPL-3.0, see
#    packages/Geometry/MinkowskiDecomposition/LICENSE): GetRaysOfKernel, BuildOrthantCone,
#    BuildUACone, GetAllFacesOfPolytope, GetEnclosingHyperPlaneIndices, BuildUAb from
#    src/MinkowskiDecompositionPolyhedra.jl (via packages/Geometry/minkowski_decomposition.jl)
#    and BuildCleanUAb from src/ChamberComplex.jl (via packages/Geometry/chamber_complex.jl),
#    gathered here in the concept-placement pass (2026); the `tol` fix of
#    GetEnclosingHyperPlaneIndices is from consolidation step 3.

# from packages/Geometry/minkowski_decomposition.jl (concept-placement pass, 2026), original
# author İsmail Tapan (MinkowskiDecomposition, src/MinkowskiDecompositionPolyhedra.jl)
"""
    GetRaysOfKernel(At::Polyhedra.Matrix{<:Real})

Get rays of ker(A)

# Arguments
- `At::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{d×m}`` a matrix whose row vectors ``a_i ∈ Z^m``
"""
function GetRaysOfKernel(At::Polyhedra.Matrix{<:Real})
    return convert(Array{Array{Rational}}, collect(eachcol(nullspacex(At))))
end

# from packages/Geometry/minkowski_decomposition.jl (concept-placement pass, 2026), original
# author İsmail Tapan (MinkowskiDecomposition, src/MinkowskiDecompositionPolyhedra.jl)
"""
    BuildOrthantCone(dim::Int, [lib::Polyhedra.Library=DefaultLib])

Build orthant cone in given dimension

# Arguments
- `dim::Int`: dimension of desired cone
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl
"""
function BuildOrthantCone(dim::Int, lib::Polyhedra.Library=DefaultLib)
    cones = Polyhedra.Array{Polyhedra.Array}(undef, dim)
    for i = 1:dim
        cone = convert(Polyhedra.Array{Rational}, zeros(dim))
        cone[i] = 1
        cones[i] = cone
    end
    return Polyhedra.polyhedron(conichull(cones...), lib)
end

# from packages/Geometry/minkowski_decomposition.jl (concept-placement pass, 2026), original
# author İsmail Tapan (MinkowskiDecomposition, src/MinkowskiDecompositionPolyhedra.jl)
"""
    BuildUACone(A::Polyhedra.Matrix{<:Real}, [lib::Polyhedra.Library=DefaultLib])

Build U(A) cone that is explained in the paper from ``A ∈ Z^{d×m}``

(alcyon note, concept-placement pass) U(A) = {b ∈ R^m : rᵀb ≥ 0 for the rays r of
ker(Aᵀ) ∩ R^m_+}: by Farkas' lemma the cone of right-hand sides b for which A x ≤ b is
feasible (the support of the chamber complex). It is not the type cone U(A)_b of a polytope,
which `BuildUAb` computes.

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl
"""
function BuildUACone(A::Polyhedra.Matrix{<:Real}, lib::Polyhedra.Library=DefaultLib)
    m = size(A, 1)
    orthantCone = BuildOrthantCone(m, lib)
    # R <- rays of ker(Aᵀ) ∩ ℝᵐ₊
    kr = GetRaysOfKernel(collect(transpose(A)))
    # kr = convert(Array{Array{Rational}}, collect(eachcol(nullspacex(collect(transpose(A))))))
    # U(A) <- {x ∈ ℝᵐ : rᵀx >= 0 for r ∈ R}
    krCone = Polyhedra.polyhedron(conichull(kr...), lib)
    Polyhedra.intersect!(krCone, hrep(orthantCone))
    removevredundancy!(krCone)
    krPosConeRays = collect(Polyhedra.rays(krCone))
    rm = size(krPosConeRays, 1)
    krHalfspaces = Array{Polyhedra.HalfSpace}(undef, rm)
    for i = 1:rm
        krHalfspaces[i] = HalfSpace(-krPosConeRays[i].a, 0)
    end
    krCone = Polyhedra.polyhedron(intersect(krHalfspaces...), lib)
    return krCone
end


# from packages/Geometry/minkowski_decomposition.jl (concept-placement pass, 2026), original
# author İsmail Tapan (MinkowskiDecomposition, src/MinkowskiDecompositionPolyhedra.jl)
"""
    GetAllFacesOfPolytope(polytope::Polyhedra.Polyhedron)

Get all faces of given polytope.
The result list is ordered by dimension of the faces (vertices, edges, ..., facets)

```
Note: it only returns 0 dimensional faces for now, it should be enough for the algorithm to work
```

# Arguments
- `polytope::Polyhedra.Polyhedron`: Polytope
"""
function GetAllFacesOfPolytope(polytope::Polyhedra.Polyhedron)
    return Polyhedra.points(polytope) #, map(hs -> HyperPlane(hs.a, hs.β), halfspaces(hrep(polytope)))))
end

# from packages/Geometry/minkowski_decomposition.jl (concept-placement pass, 2026), original
# author İsmail Tapan (MinkowskiDecomposition, src/MinkowskiDecompositionPolyhedra.jl)
"""
    GetEnclosingHyperPlaneIndices(hyperplanes::Array{HyperPlane}, face::Vector{<:Real})

Filter the hyperplanes which are superset of the given face (contains the face).
```
Note: it only works for 0 dimensional faces for now, it should be enough for the algorithm to work
```

# Arguments
- `hyperplanes::Array{HyperPlane}`: HyperPlane set to be filtered
- `face::Vector{<:Real}`: Face to be checked if it's a subset of the hyperplanes
"""
function GetEnclosingHyperPlaneIndices(hyperplanes::Array{HyperPlane}, face::Vector{<:Real})
    m = size(hyperplanes, 1)
    I = Array{Int}(undef, m)
    count = 0
    for i = 1:m
        hyperplane = hyperplanes[i]
        # consolidation step 3: fixed. `Polyhedra.in(face, hyperplane)` without the `tol`
        # keyword throws UndefKeywordError(:tol) in Polyhedra.jl 0.9 when the coefficient types
        # differ (here Rational{BigInt} vertices and Int hyperplanes: Polyhedra's exact
        # `_isapprox` method needs one type, the generic one needs `tol`); this broke every
        # CalculateSummands call. The tolerance is now passed (exact comparison for exact types).
        T = promote_type(eltype(face), eltype(hyperplane.a), typeof(hyperplane.β))
        tol = T <: AbstractFloat ? Base.rtoldefault(T) : zero(T)   # Polyhedra's own defaults
        if Polyhedra.in(face, hyperplane; tol = tol)
            count += 1
            I[count] = i
        end
    end
    return I, count
end

# from packages/Geometry/minkowski_decomposition.jl (concept-placement pass, 2026), original
# author İsmail Tapan (MinkowskiDecomposition, src/MinkowskiDecompositionPolyhedra.jl)
"""
    MinkowskiSummandsPolyhedra(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, [lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=true])

Compute all Minkowski Decompositions of a given, integral d-dimensional polytope ``P = {x ∈ R^d : Ax ≤ b}``

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{<:Real}`: ``b ∈ R^m``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl

# Keyword Arguments
- `ignoreScaling::Bool=false`: option to ignore scaling calculations and adding 0 dimensioned summands
"""
function BuildUAb(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=true)
    @assert (size(A, 1) == size(b, 1)) "Wrong Usage A: $(size(A)) b: $(size(b,1))"
    m = size(A, 1)
    dim = size(A, 2)
    @debug "Dim: $dim, m: $m"
    # Hᵢ⁻ <- {x ∈ R : aᵢx ≤ bᵢ}
    # Hᵢ <- {x ∈ R : aᵢx = bᵢ}
    H, H_ = BuildHyperPlanesAndHalfSpaces(A, b)
    polytope = BuildPolyhedraPolytope(A, b, lib)
    @assert (!Polyhedra.isempty(polytope)) "Input polytope is empty"
    # R <- rays of ker(Aᵀ) ∩ ℝᵐ₊
    # U(A) <- {x ∈ ℝᵐ : rᵀx >= 0 for r ∈ R}
    UA = BuildUACone(A, lib)
    # U(A)ᵦ <- U(A)
    UAb = UA
    # for k <- 0...dim(P)-1 do
    # for F face with dim(F) = k do
    faces = collect(GetAllFacesOfPolytope(polytope))
    for f_i in eachindex(faces)
        @debug "$f_i of $(size(faces,1))"
        face = faces[f_i]
        # println("$f_i of $(size(faces, 1))")
        # I <- {i₁,...,iₗ} ⊆ [m] such that F ⊆ Hᵢₛ
        I, s = GetEnclosingHyperPlaneIndices(H, face)
        Af = Matrix{Rational}(undef, m + s, dim)
        for i in 1:m
            Af[i, :] = A[i, :]
        end
        for i in 1:s
            Af[m+i, :] = -A[I[i], :]
        end
        UAf_ = BuildUACone(Af, lib)
        hsAf_ = collect(halfspaces(UAf_))
        if size(hsAf_, 1) > 0
            AUAf = Matrix{Rational}(undef, size(hsAf_, 1), size(hsAf_[1].a, 1) - s)
            for i ∈ eachindex(hsAf_)
                hsAf_[i]
                AUAf[i, :] = hsAf_[i].a[1:end-s]
                for j in 1:s
                    index = I[j]
                    AUAf[i, index] -= hsAf_[i].a[end-s+j]
                end
            end
            bUAf = convert(Polyhedra.Array{Rational}, zeros(size(AUAf, 1)))
            UAf = BuildPolyhedraPolytope(AUAf, bUAf, lib)
            UAb = UAb ∩ UAf
            removehredundancy!(UAb)
            removevredundancy!(UAb)
        end
    end
    return UAb
end

# from packages/Geometry/chamber_complex.jl (concept-placement pass, 2026), original author
# İsmail Tapan (MinkowskiDecomposition, src/ChamberComplex.jl)
# The type cone U(A)_b of `BuildUAb` without the rays whose polytope {x : A x ≤ r} is a point
# (they only produce translations): the cones of the chamber complex.
function BuildCleanUAb(A::Matrix{<:Real}, b::Vector{<:Real}, lib::Polyhedra.Library=DefaultLib)
    UAb = BuildUAb(A, b, lib, ignoreScaling=true)
    # remove 0 dimensional summand producing rays and lines from cone
    rs = collect(Polyhedra.rays(UAb))
    nrs = Polyhedra.Ray[]
    for r in rs
        pr = BuildPolyhedraPolytope(A, r.a, lib)
        if Polyhedra.dim(pr) > 0
            push!(nrs, r)
        end
    end
    newUab = Polyhedra.polyhedron(Polyhedra.conichull(nrs...), lib)
    return newUab
end
