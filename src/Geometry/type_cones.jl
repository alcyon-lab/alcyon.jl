# Type cones: the type cone U(A)_b (`BuildUAb`) of the polytope P = {x : A x ≤ b}, the cone in
# the space R^m of right-hand sides of the b' giving polytopes with the normal fan of P (its
# rays give the Minkowski summands of P); `BuildCleanUAb`, the type cone without the rays that
# only produce translations. The type cone is what the Minkowski decomposition
# (minkowski_decomposition.jl) is computed from. The type cone U(A)_b is the chamber of b in the
# chamber complex of A, and it is defined through it: U(A) (`BuildUACone`), the chamber of b
# (`_chamber_of`) and its helpers are in chamber_complex.jl, loaded before this file (layout
# restructure of 2026: before, the walk of the chamber complex called BuildCleanUAb here). The
# cones are Polyhedra.jl polyhedra built with the library `lib` (default DefaultLib).
# The ways to compute U(A)_b are chosen by `_type_cone_by(A, b, lib, method)` (the `method`
# keyword of CalculateSummands, minkowski_decomposition, indecomposable_summands,
# isdecomposable): `:type_cone` (`BuildUAb`, the default: the chamber of b computed from the
# vertices, U(A) cut by the relations under which each vertex persists), `:normal_fan`
# (`_type_cone_normal_fan`, here: the relations under which each face persists, from the cones
# of the normal fan) and `:chamber` (the chamber of b as the intersection of the basis cones
# containing it, chamber_complex.jl).
#
# Part of alcyon.Geometry (module file src/Geometry/Geometry.jl). Authors and origin:
#  - İsmail Tapan, MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition):
#    BuildUAb from src/MinkowskiDecompositionPolyhedra.jl (via
#    src/Geometry/minkowski_decomposition.jl) and BuildCleanUAb from src/ChamberComplex.jl (via
#    src/Geometry/chamber_complex.jl), gathered here in the concept-placement pass (2026) with
#    GetRaysOfKernel, BuildOrthantCone, BuildUACone, GetAllFacesOfPolytope and
#    GetEnclosingHyperPlaneIndices; in the layout restructure of 2026 those helpers and the
#    algorithms of BuildUAb and BuildCleanUAb moved to chamber_complex.jl (`_chamber_by_vertices`,
#    `_walk_chamber`), and BuildUAb, BuildCleanUAb here call them.
#  - XLVII-47 (git name; email mucahitucer), alcyon-lab branch minkDecomp (2022; commit
#    "MinkDecomp imp. added - ChamberComplex impl. added"): the type cone from the normal fan,
#    src/MinkowskiDecomp/MinkowskiDecomposition.jl (facetDictionary, setupRing, getFaces,
#    getRelationForFace, getAllRelation, createCone, computeSummand, computeAllSummands,
#    MinkowskiDecomposition; its createU is `_feasibility_cone` in chamber_complex.jl), and the
#    type cone as a chamber, MinDecompChamber.jl (its Chamber is `_chamber_of(...; method =
#    :basis_cones)` in chamber_complex.jl). Ported off Oscar in the clean-up of 2026 into minkowski_alternatives.jl,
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

# from src/Geometry/minkowski_decomposition.jl (concept-placement pass, 2026), original
# author İsmail Tapan (MinkowskiDecomposition, src/MinkowskiDecompositionPolyhedra.jl). Since the
# layout restructure of 2026 the algorithm (U(A) cut by the relations under which each vertex
# of the polytope persists) is `_chamber_by_vertices` of chamber_complex.jl: the type cone
# U(A)_b is the chamber of b in the chamber complex of A (the cell that has b in its relative
# interior), and BuildUAb computes it as such. (`ignoreScaling` was never used by the algorithm.)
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
BuildUAb(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=true) =
    _chamber_of(A, b, lib; method = :vertices)

# from src/Geometry/chamber_complex.jl (concept-placement pass, 2026), original author
# İsmail Tapan (MinkowskiDecomposition, src/ChamberComplex.jl): the type cone U(A)_b of `BuildUAb`
# without the rays whose polytope {x : A x ≤ r} is a point (they only produce translations) and
# without its lines, the cones of the walk of the chamber complex. Since the layout restructure
# of 2026 its code is `_walk_chamber` of chamber_complex.jl (the chamber of b as the walk uses it).
BuildCleanUAb(A::Matrix{<:Real}, b::Vector{<:Real}, lib::Polyhedra.Library=DefaultLib) =
    _walk_chamber(A, b, lib)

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
# chamber complex as the intersection of the basis cones containing b, XLVII-47's
# MinDecompChamber.jl; `_chamber_of(...; method = :basis_cones)`, chamber_complex.jl)
function _type_cone_by(A::AbstractMatrix, b::AbstractVector, lib::Polyhedra.Library, method::Symbol;
                       ignoreScaling::Bool = false)
    method === :type_cone && return BuildUAb(A, b, lib; ignoreScaling)
    method === :normal_fan && return _type_cone_normal_fan(A, b, lib)
    method === :chamber && return _chamber_of(A, b, lib; method = :basis_cones)
    throw(ArgumentError("unknown method $(repr(method)) of the Minkowski decomposition (:type_cone, :normal_fan or :chamber)"))
end
