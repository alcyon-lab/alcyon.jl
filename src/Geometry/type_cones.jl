# Type cones: cones in the space R^m of right-hand sides b of A x ≤ b. U(A) (`BuildUACone`),
# the cone of the b for which A x ≤ b is feasible, and the type cone U(A)_b (`BuildUAb`) of the
# polytope P = {x : A x ≤ b}, the cone of the b' giving polytopes with the normal fan of P (its
# rays give the Minkowski summands of P); `BuildCleanUAb`, the type cone without the rays that
# only produce translations. The type cone is what the Minkowski decomposition
# (minkowski_decomposition.jl) is computed from, and the walk of the chamber complex
# (chamber_complex.jl) computes its chambers as type cones. The cones are Polyhedra.jl
# polyhedra built with the library `lib` (default DefaultLib).
# All the ways to compute U(A)_b are here, chosen by `_type_cone_by(A, b, lib, method)` (the
# `method` keyword of CalculateSummands, minkowski_decomposition, indecomposable_summands,
# isdecomposable): `:type_cone` (`BuildUAb`, the default: U(A) cut by the relations under which
# each vertex persists), `:normal_fan` (`_type_cone_normal_fan`: the relations under which each
# face persists, from the cones of the normal fan) and `:chamber` (`_chamber_of`, the chamber
# of b in the chamber complex, chamber_complex.jl).
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin:
#  - İsmail Tapan, MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition):
#    GetRaysOfKernel, BuildOrthantCone,
#    BuildUACone, GetAllFacesOfPolytope, GetEnclosingHyperPlaneIndices, BuildUAb from
#    src/MinkowskiDecompositionPolyhedra.jl (via packages/Geometry/minkowski_decomposition.jl)
#    and BuildCleanUAb from src/ChamberComplex.jl (via packages/Geometry/chamber_complex.jl),
#    gathered here in the concept-placement pass (2026); the `tol` fix of
#    GetEnclosingHyperPlaneIndices is from consolidation step 3.
#  - XLVII-47 (git name; email mucahitucer), alcyon-lab branch minkDecomp (2022; commit
#    "MinkDecomp imp. added - ChamberComplex impl. added"): the type cone from the normal fan,
#    src/MinkowskiDecomp/MinkowskiDecomposition.jl (facetDictionary, setupRing, getFaces,
#    getRelationForFace, getAllRelation, createCone, computeSummand, computeAllSummands,
#    MinkowskiDecomposition; its createU is `_feasibility_cone` in chamber_complex.jl), and the
#    type cone as a chamber, MinDecompChamber.jl (its Chamber is `_chamber_of` in
#    chamber_complex.jl). Ported off Oscar in the clean-up of 2026 into minkowski_alternatives.jl,
#    folded into this file and chamber_complex.jl in the same clean-up. The port: the
#    algorithms are unchanged; Oscar (not a dependency of alcyon) is replaced by alcyon's own
#    objects: `normal_fan(Oscar.Polyhedron(A, b))` and its `cones(NF, d)` / `rays(cone)` by
#    alcyon's `normal_fan(Polytope(A, b))` (fans.jl), whose maximal cones are closed under
#    intersection to give every cone of the fan (each cone of the normal fan is the
#    intersection of the maximal cones of the vertices of its face), the input `P.FACETS` of an
#    Oscar polytope by the integral facet system of alcyon's Polytope (`_polytope_facet_input`,
#    polyhedra.jl); the polynomial ring of setupRing (AbstractAlgebra's PolynomialRing, used
#    only to write the linear relations in the variables b_1, ..., b_m) by coefficient vectors,
#    and the Bijection of facetDictionary (Bijections.jl) by the row indices of A;
#    computeSummand is the per-ray step of `BuildSummandsFromUAb` (minkowski_decomposition.jl:
#    translate the polytope {x : A x ≤ r} to a vertex at the origin and scale it to a primitive
#    integral polytope), so the type cones computed here go through `BuildSummandsFromUAb`,
#    which also gives the scaled decomposition; the demo `main(i)`
#    (`MinkowskiDecomposition(cube(i).pm_polytope)` with `@time`) is dropped, and so is the
#    unused intersection `NP = P ∩ U(A)` of createCone (the relations already imply U(A): those
#    of a vertex include the conditions of U(A)).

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

# =============================================================================================
# The type cone from the normal fan (method = :normal_fan) and the choice among the methods
# (XLVII-47; from packages/Geometry/minkowski_alternatives.jl, clean-up of 2026, original author
# XLVII-47, alcyon-lab branch minkDecomp, MinkowskiDecomposition.jl)
# =============================================================================================

# the row index of A of a ray of a cone of the normal fan (getFaces: the ray -r of Oscar's inner
# normal fan was looked up in the Bijection rows of A <-> b_i)
function _facet_index_of_ray(A::AbstractMatrix, r::AbstractVector)
    parallel(a) = LinearAlgebra.dot(a, r) > 0 &&
        all(_eq(a[i] * r[j], a[j] * r[i]) for i in eachindex(r), j in eachindex(r))
    idx = [i for i in 1:size(A, 1) if parallel(A[i, :])]
    length(idx) == 1 || throw(ArgumentError(isempty(idx) ?
        "a facet normal $(r) is not a row of A" : "rows $(idx) of A have the same direction"))
    return idx[1]
end

# getFaces: for every cone of dimension ≥ 1 of the normal fan of P = {x : A x ≤ b}, the indices
# of its rays (the facets containing the corresponding face of P). alcyon's normal_fan gives the
# maximal cones (one for each vertex); every other cone is an intersection of maximal cones (the
# normal cone of a face is the intersection of the normal cones of its vertices), and its rays
# are the common rays.
function _normal_fan_cones(A::AbstractMatrix, P::Polytope)
    NF = normal_fan(P)
    maximal = unique([Set(_facet_index_of_ray(A, r.direction) for r in c.rays) for c in maximal_cones(NF)])
    found = Set(maximal)
    todo = collect(found)
    while !isempty(todo)
        s = pop!(todo)
        for t in maximal
            u = intersect(s, t)
            if !isempty(u) && !(u in found)
                push!(found, u)
                push!(todo, u)
            end
        end
    end
    return [sort!(collect(s)) for s in found]
end

# getRelationForFace: the face F with facet indices I persists for the right-hand sides b with
# (b, -b_I) ∈ U(A_F), A_F = [A; -A_I]; each halfspace -r·(b, b') ≤ 0 of U(A_F) gives the linear
# relation c·b ≥ 0 with c = r[1:m] - Σ_k r[m+k] e_{I_k} (the nonzero ones are kept)
function _type_cone_face_relations(A::AbstractMatrix, I::Vector{Int}, lib::Polyhedra.Library)
    m = size(A, 1)
    UAF = _feasibility_cone(vcat(A, -A[I, :]), lib)   # U(A_F), chamber_complex.jl
    relations = Vector[]
    for h in Polyhedra.halfspaces(UAF)
        r = -collect(h.a)
        c = r[1:m]
        for (k, i) in enumerate(I)
            c[i] -= r[m+k]
        end
        any(!iszero, c) && push!(relations, c)
    end
    return relations
end

# createCone (with getAllRelation): the type cone U(A)_b = {b' : c·b' ≥ 0 for every relation c}
# as a Polyhedra.jl polyhedron (its lineality space is the translations A t)
function _type_cone_normal_fan(A::AbstractMatrix, b::AbstractVector, lib::Polyhedra.Library)
    P = Polytope(A, b; lib)
    relations = Vector[]
    for I in _normal_fan_cones(A, P)
        append!(relations, _type_cone_face_relations(A, I, lib))
    end
    unique!(relations)
    m = size(A, 1)
    isempty(relations) && return _polyhedra_whole_space(m, lib)
    E = permutedims(reduce(hcat, [-c for c in relations]))
    return Polyhedra.polyhedron(Polyhedra.hrep(E, zeros(eltype(E), size(E, 1))), lib)
end

# the type cone of P = {x : A x ≤ b} by the method `method` (a Polyhedra.jl polyhedron in the
# space R^m of right-hand sides): :type_cone (BuildUAb, İsmail Tapan; the default),
# :normal_fan (XLVII-47's MinkowskiDecomposition.jl) or :chamber (the chamber of b in the
# chamber complex, XLVII-47's MinDecompChamber.jl; `_chamber_of`, chamber_complex.jl)
function _type_cone_by(A::AbstractMatrix, b::AbstractVector, lib::Polyhedra.Library, method::Symbol;
                       ignoreScaling::Bool = false)
    method === :type_cone && return BuildUAb(A, b, lib; ignoreScaling)
    method === :normal_fan && return _type_cone_normal_fan(A, b, lib)
    method === :chamber && return _chamber_of(A, b, lib)
    throw(ArgumentError("unknown method $(repr(method)) of the Minkowski decomposition (:type_cone, :normal_fan or :chamber)"))
end
