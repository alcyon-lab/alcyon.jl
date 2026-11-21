# Alternative algorithms for the Minkowski decomposition and the chamber complex:
# `minkowski_decomposition(P; method = :normal_fan)` (the type cone from relations on all faces
# of the normal fan), `minkowski_decomposition(P; method = :chamber)` (the type cone as the
# chamber of b in the chamber complex), `chamber_complex(A; method = :subsets)` (the chamber
# complex from intersections of subsets of the basis cones). The default methods, `:type_cone`
# and `:walk`, are in minkowski_decomposition.jl and chamber_complex.jl.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin:
#  - XLVII-47 (git name; email mucahitucer), alcyon-lab branch minkDecomp (2022; commit
#    "MinkDecomp imp. added - ChamberComplex impl. added"): src/MinkowskiDecomp/
#    MinkowskiDecomposition.jl (this file is that one, moved with git mv: createU,
#    facetDictionary, setupRing, getFaces, getRelationForFace, getAllRelation, createCone,
#    computeSummand, computeAllSummands, MinkowskiDecomposition), src/MinkowskiDecomp/
#    MinDecompChamber.jl (find_Is, Chamber, its copies of createU and computeSummand,
#    MinkowskiDecomposition) and src/ChamberComplex/ChamberComplex.jl (issubseth, issubsetv,
#    helper, powerset_f, find_Is, CheckR, last, ChamberComplex). The three files were in
#    packages/Geometry/alternatives/ from consolidation step 3 until this port (2026), where
#    they were not loaded by alcyon.
#  - Port (clean-up of 2026, the user's decision: merge them into alcyon.Geometry as alternative
#    methods): the algorithms are unchanged; what changed is
#      * Oscar (not a dependency of alcyon) is replaced by alcyon's own objects:
#        `normal_fan(Oscar.Polyhedron(A, b))` and its `cones(NF, d)` / `rays(cone)` by alcyon's
#        `normal_fan(Polytope(A, b))` (fans.jl), whose maximal cones are closed under
#        intersection to give every cone of the fan (each cone of the normal fan is the
#        intersection of the maximal cones of the vertices of its face); the input
#        `P.FACETS` of an Oscar polytope by the integral facet system of alcyon's Polytope
#        (`_type_cone_input`, minkowski_decomposition.jl);
#      * the polynomial ring of setupRing (AbstractAlgebra's PolynomialRing, used only to write
#        the linear relations in the variables b_1, ..., b_m) by coefficient vectors, and the
#        Bijection of facetDictionary (Bijections.jl) by the row indices of A;
#      * AbstractAlgebra's MatrixSpace / right_kernel / rref (removed from current
#        AbstractAlgebra) by the exact null space `nullspacex` (LinearAlgebraX), the
#        Combinatorics.jl `powerset(1:m, d, d)` by `IterTools.subsets(1:m, d)`;
#      * the methods of Base.issubset on Polyhedra.jl types (type piracy) are the private
#        `_xlvii_issubset`, and `last` (which shadowed Base.last) is `_xlvii_minimal_cells`;
#      * `printf("matrix is not full rank")` (not a Julia function) is an ArgumentError, the
#        global `lib = CDDLib.Library()` is the `lib` argument (default DefaultLib, exact);
#      * computeSummand is the per-ray step of `BuildSummandsFromUAb` (minkowski_decomposition.jl:
#        translate the polytope {x : A x ≤ r} to a vertex at the origin and scale it to a
#        primitive integral polytope), so the type cones computed here go through
#        `BuildSummandsFromUAb`, which also gives the scaled decomposition;
#      * the demo `main(i)` (`MinkowskiDecomposition(cube(i).pm_polytope)` with `@time`) is
#        dropped, and so is the unused intersection `NP = P ∩ U(A)` of createCone (the relations
#        already imply U(A): those of a vertex include the conditions of U(A)).

# =============================================================================================
# Shared helpers
# =============================================================================================

# a basis of the null space of M (exact for exact entries), as Rational{BigInt} vectors
_xlvii_kernel_basis(M::AbstractMatrix) =
    [Rational{BigInt}.(c) for c in eachcol(nullspacex(M)) if any(!iszero, c)]

# the subspace ker(Aᵀ) ⊆ R^m as a Polyhedra.jl polyhedron (lines only)
function _xlvii_kernel(A::AbstractMatrix, lib::Polyhedra.Library)
    m = size(A, 1)
    K = _xlvii_kernel_basis(collect(transpose(A)))
    isempty(K) && return Polyhedra.polyhedron(Polyhedra.vrep([zeros(Rational{BigInt}, m)]), lib)
    return Polyhedra.polyhedron(Polyhedra.vrep([Polyhedra.Line(k) for k in K]), lib)
end

# R^m as a Polyhedra.jl polyhedron (no inequalities)
_xlvii_whole_space(m::Int, lib::Polyhedra.Library) =
    Polyhedra.polyhedron(Polyhedra.hrep(zeros(Rational{BigInt}, 0, m), Rational{BigInt}[]), lib)

# createU of XLVII-47: U(A) = {b ∈ R^m : P_b ≠ ∅}, as the halfspaces -r·b ≤ 0 for the rays r of
# ker(Aᵀ) ∩ R^m_+ (Farkas). The same cone as `BuildUACone`, but from the subspace ker(Aᵀ)
# itself (lines), not from the conic hull of a basis of it.
function _xlvii_feasibility_cone(A::AbstractMatrix, lib::Polyhedra.Library = DefaultLib)
    m = size(A, 1)
    E = Matrix{Rational{BigInt}}(LinearAlgebra.I, m, m)
    orthant = Polyhedra.polyhedron(Polyhedra.vrep([Polyhedra.Ray(E[i, :]) for i in 1:m]), lib)
    posker = Polyhedra.intersect(orthant, _xlvii_kernel(A, lib))
    R = [-collect(Polyhedra.coord(r)) for r in Polyhedra.rays(posker)]
    isempty(R) && return _xlvii_whole_space(m, lib)
    H = permutedims(reduce(hcat, R))
    return Polyhedra.polyhedron(Polyhedra.hrep(H, zeros(eltype(H), size(H, 1))), lib)
end

# the cone C_S = {A t + s : s ≥ 0, s_i = 0 for i ∈ S} ⊆ R^m of the right-hand sides b for which
# the rows S can be tight at a point of {x : A x ≤ b} (XLVII-47: `vrep(Acolums, find_Is(S, m))`,
# the lines spanned by the columns of A and the rays e_i, i ∉ S; the zero rays of find_Is for
# i ∈ S are left out)
function _xlvii_basis_cone(A::AbstractMatrix, S, lib::Polyhedra.Library)
    m, d = size(A)
    E = Matrix{Rational{BigInt}}(LinearAlgebra.I, m, m)
    ls = [Polyhedra.Line(Rational{BigInt}.(A[:, j])) for j in 1:d]
    rs = [Polyhedra.Ray(E[:, i]) for i in 1:m if !(i in S)]
    return Polyhedra.polyhedron(Polyhedra.vrep(ls, rs), lib)
end

function _xlvii_full_rank(A::AbstractMatrix)
    _rank(_exact_matrix(A)) == size(A, 2) ||
        throw(ArgumentError("the matrix A is not of full column rank (XLVII-47's methods need it)"))
end

# b in the Polyhedra.jl polyhedron p, with b converted to the coefficient type of p (Polyhedra's
# exact membership test needs one coefficient type)
_xlvii_in(b::AbstractVector, p::Polyhedra.Polyhedron) =
    Polyhedra.in(convert(Vector{Polyhedra.coefficient_type(p)}, b), p)

# =============================================================================================
# method = :normal_fan (XLVII-47's MinkowskiDecomposition.jl)
# =============================================================================================

# the row indices of A of the rays of a cone of the normal fan (getFaces: the ray -r of Oscar's
# inner normal fan was looked up in the Bijection rows of A <-> b_i)
function _xlvii_ray_index(A::AbstractMatrix, r::AbstractVector)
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
function _xlvii_normal_fan_faces(A::AbstractMatrix, P::Polytope)
    NF = normal_fan(P)
    maximal = unique([Set(_xlvii_ray_index(A, r.direction) for r in c.rays) for c in maximal_cones(NF)])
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
function _xlvii_face_relations(A::AbstractMatrix, I::Vector{Int}, lib::Polyhedra.Library)
    m = size(A, 1)
    UAF = _xlvii_feasibility_cone(vcat(A, -A[I, :]), lib)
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
function _xlvii_normal_fan_type_cone(A::AbstractMatrix, b::AbstractVector, lib::Polyhedra.Library)
    P = Polytope(A, b; lib)
    relations = Vector[]
    for I in _xlvii_normal_fan_faces(A, P)
        append!(relations, _xlvii_face_relations(A, I, lib))
    end
    unique!(relations)
    m = size(A, 1)
    isempty(relations) && return _xlvii_whole_space(m, lib)
    E = permutedims(reduce(hcat, [-c for c in relations]))
    return Polyhedra.polyhedron(Polyhedra.hrep(E, zeros(eltype(E), size(E, 1))), lib)
end

# =============================================================================================
# method = :chamber (XLVII-47's MinDecompChamber.jl)
# =============================================================================================

# Chamber: the chamber of b in the chamber complex of A, U(A) ∩ ⋂ {C_S : |S| = d, b ∈ C_S}
# (the intersection of all basis cones containing b), whose rays are those of the type cone
function _xlvii_chamber(A::AbstractMatrix, b::AbstractVector, lib::Polyhedra.Library)
    m, d = size(A)
    _xlvii_full_rank(A)
    chamber = _xlvii_feasibility_cone(A, lib)
    for S in IterTools.subsets(1:m, d)
        CS = _xlvii_basis_cone(A, S, lib)
        if _xlvii_in(b, CS)
            chamber = Polyhedra.intersect(chamber, CS)
        end
    end
    removehredundancy!(chamber)
    return chamber
end

# the type cone of P = {x : A x ≤ b} by the method `method` (a Polyhedra.jl polyhedron in the
# space R^m of right-hand sides): :type_cone (BuildUAb, İsmail Tapan; the default),
# :normal_fan or :chamber (XLVII-47)
function _type_cone_by(A::AbstractMatrix, b::AbstractVector, lib::Polyhedra.Library, method::Symbol;
                       ignoreScaling::Bool = false)
    method === :type_cone && return BuildUAb(A, b, lib; ignoreScaling)
    method === :normal_fan && return _xlvii_normal_fan_type_cone(A, b, lib)
    method === :chamber && return _xlvii_chamber(A, b, lib)
    throw(ArgumentError("unknown method $(repr(method)) of the Minkowski decomposition (:type_cone, :normal_fan or :chamber)"))
end

# =============================================================================================
# chamber_complex(A; method = :subsets) (XLVII-47's ChamberComplex.jl)
# =============================================================================================

# issubseth / issubsetv of XLVII-47 (they were Base.issubset methods on Polyhedra.jl types):
# p ⊆ q by the H-representation of q, or by the V-representation of p
_xlvii_issubseth(p, h) = all(el -> issubset(p, el), Polyhedra.hyperplanes(h)) &&
                         all(el -> issubset(p, el), Polyhedra.halfspaces(h))
_xlvii_issubsetv(v, q) = all(el -> el in q, Polyhedra.lines(v)) &&
                         all(el -> el in q, Polyhedra.rays(v)) && all(el -> el in q, points(v))
function _xlvii_issubset(p::Polyhedra.Polyhedron, q::Polyhedra.Polyhedron)
    # H-representation first (as XLVII-47 did), unless only p's V-representation is known
    if Polyhedra.hrepiscomputed(q) || !Polyhedra.vrepiscomputed(p)
        return _xlvii_issubseth(p, Polyhedra.hrep(q))
    else
        return _xlvii_issubsetv(Polyhedra.vrep(p), q)
    end
end

# CheckR: every ray r gives a polytope {x : A x ≤ r} of positive dimension (no rays: false)
function _xlvii_check_rays(A::AbstractMatrix, R, lib::Polyhedra.Library)
    isempty(R) && return false
    for r in R
        q = Polyhedra.polyhedron(Polyhedra.hrep(A, collect(Polyhedra.coord(r))), lib)
        Polyhedra.dim(q) <= 0 && return false
    end
    return true
end

# helper / powerset_f: the intersections K of the subsets of the cones L (depth first, in
# lexicographic order of the index subsets; a branch is cut when K ∩ ker(Aᵀ) is {0}); every
# K ∩ ker(Aᵀ) whose rays pass CheckR is stored by dimension in `found`. As in XLVII-47's
# helper, the subset of all the cones is not visited (`noutput + 1 == last` stops).
function _xlvii_subsets!(found::Dict{Int,Vector{Any}}, L, first::Int, last::Int, noutput::Int,
                         inter, kernel, A, lib)
    first == last + 1 && return
    noutput + 1 == last && return
    for i in first:last
        K = inter === nothing ? L[i] : Polyhedra.intersect(inter, L[i])
        KK = Polyhedra.intersect(K, kernel)
        k = Polyhedra.dim(KK)
        k == 0 && continue
        if _xlvii_check_rays(A, collect(Polyhedra.rays(K)), lib)
            push!(get!(found, k, Any[]), KK)
        end
        _xlvii_subsets!(found, L, i + 1, last, noutput + 1, K, kernel, A, lib)
    end
end

# `last` of XLVII-47: of a list of cones, the minimal ones (a cone containing another one of the
# list is dropped; of equal cones one is kept)
function _xlvii_minimal_cells(cells::AbstractVector)
    C = Any[c for c in cells]
    keep = trues(length(C))
    for i in eachindex(C)
        keep[i] || continue
        for j in eachindex(C)
            (i == j || !keep[j]) && continue
            _xlvii_issubset(C[i], C[j]) && (keep[j] = false)
        end
    end
    return C[keep]
end

# ChamberComplex of XLVII-47: the cones C_S of all d-subsets S of the rows, all intersections of
# subsets of them cut with ker(Aᵀ), and of each dimension the minimal ones
function _xlvii_chamber_complex(A::AbstractMatrix, lib::Polyhedra.Library)
    m, d = size(A)
    _xlvii_full_rank(A)
    cones = [_xlvii_basis_cone(A, S, lib) for S in IterTools.subsets(1:m, d)]
    found = Dict{Int,Vector{Any}}()
    _xlvii_subsets!(found, cones, 1, length(cones), 0, nothing, _xlvii_kernel(A, lib), A, lib)
    cells = Polyhedra.Polyhedron[]
    for k in sort!(collect(keys(found)))
        append!(cells, _xlvii_minimal_cells(found[k]))
    end
    return cells
end
