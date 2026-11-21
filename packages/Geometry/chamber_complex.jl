# The chamber complex of a matrix A ∈ Z^{m×d} (rows: facet normals): a subdivision of the cone
# U(A) ⊆ R^m of the right-hand sides b for which A x ≤ b is feasible into cones, the chambers,
# with b in one chamber when b lies in the same basis cones C_S = {A t + s : s ≥ 0, s_i = 0 for
# i ∈ S} (S a set of d rows: the b for which the rows S can be tight at a point of
# {x : A x ≤ b}); the full-dimensional chambers are the type cones U(A)_b of the polytopes
# {x : A x ≤ b}, the chamber complex their common refinement. Two algorithms,
# `chamber_complex(A; method = :walk)` (the default) and `method = :subsets`.
# Contents: the walk (FindOuterFeasibleBs, ChamberComplex); U(A), the basis cones and the
# chamber of b (`_feasibility_cone`, `_basis_cone`, `_chamber_of`; the `:chamber` method of the
# Minkowski decomposition, type_cones.jl, uses `_chamber_of`); the chamber complex by subsets
# of basis cones (`_chamber_complex_subsets` and its helpers); `chamber_complex`.
# Dependencies: the helpers on Polyhedra.jl polyhedra of cones.jl, `BuildPolyhedraPolytope`
# (polyhedra_backend.jl) and `_polytope_facet_input` (polyhedra.jl). The walk computes each
# chamber as a type cone (`BuildCleanUAb`, type_cones.jl, loaded after this file): that is its
# one use of the type-cone code; `:subsets` does not use it.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin:
#  - İsmail Tapan, MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition):
#    src/ChamberComplex.jl (this file is that
#    one, moved with git mv): the walk. Uses the type cones (BuildCleanUAb, which was here, and BuildUAb;
#    type_cones.jl since the concept-placement pass), BuildPolyhedraPolytope
#    (polyhedra_backend.jl) and the cone helpers of src/Helpers.jl (cones.jl).
#  - Consolidation step 3 (2026): `chamber_complex` for alcyon's Polytope / matrices, returning
#    alcyon Polyhedra.
#  - XLVII-47 (git name; email mucahitucer), alcyon-lab branch minkDecomp (2022; commit
#    "MinkDecomp imp. added - ChamberComplex impl. added"): src/ChamberComplex/ChamberComplex.jl
#    (find_Is, helper, powerset_f, CheckR, last, ChamberComplex: `method = :subsets`) and the
#    U(A) and chamber of src/MinkowskiDecomp/MinkowskiDecomposition.jl (createU) and
#    MinDecompChamber.jl (find_Is, Chamber). Ported off Oscar in the clean-up of 2026 into
#    minkowski_alternatives.jl, then (same clean-up) folded into this file, type_cones.jl and
#    cones.jl; the port: the algorithms are unchanged, AbstractAlgebra's MatrixSpace /
#    right_kernel / rref by the exact null space `nullspacex` (LinearAlgebraX), Combinatorics'
#    `powerset(1:m, d, d)` by `IterTools.subsets(1:m, d)`, the Base.issubset methods on
#    Polyhedra.jl types (type piracy) by the private `_polyhedron_issubset` (cones.jl), `last`
#    (which shadowed Base.last) by `_minimal_cells`, `printf("matrix is not full rank")` (not
#    a Julia function) by an ArgumentError, the global `lib = CDDLib.Library()` by the `lib`
#    argument (default DefaultLib, exact).

export ChamberComplex, chamber_complex

function FindOuterFeasibleBs(A::Polyhedra.Matrix{<:Real}, uab::Polyhedra.Polyhedron)
    newBs = []
    startPoint = SelectPointInsideCone(uab)
    normals = GetFacetNormalsOfCone(uab)
    for i = eachindex(normals)
        normal = normals[i]
        lambda = dot(normal, -startPoint) / dot(normal, normal)
        intersectionPoint = startPoint + (lambda + 1 // 10000) * normal
        p = BuildPolyhedraPolytope(A, intersectionPoint)
        if !Polyhedra.isempty(p)
            push!(newBs, intersectionPoint)
        end
    end
    return newBs
end

function ChamberComplex(A::Matrix{<:Real}, uab::Polyhedra.Polyhedron, computedCones::Vector{Polyhedra.Polyhedron}, lib::Polyhedra.Library=DefaultLib; depth::Int=1)
    push!(computedCones, uab)
    @debug "$depth| ---"
    bs = FindOuterFeasibleBs(A, uab)
    @debug "$depth|$(size(bs,1)) feasible b found"
    for newB in bs
        newUab = BuildCleanUAb(A, newB, lib)
        found = false
        for (coneIndex, oldCone) in enumerate(computedCones)
            if IsInsideAnotherCone(newUab, oldCone)
                found = true
                # TODO: this step causes skipping some chambers, for now clearing non-top dimensional chambers is done after computing all chambers
                # elseif IsInsideAnotherCone(oldCone, newUab)
                #     computedCones[coneIndex] = newUab
                #     found = true
            end
        end
        if !found
            @debug "$depth| not found $newB"
            ChamberComplex(A, newUab, computedCones, lib, depth=depth + 1)
        end
    end
end

"""
    ChamberComplex(A, b[, lib]) -> Vector{Polyhedra.Polyhedron}
    ChamberComplex(A[, lib])
    ChamberComplex(poly::Polyhedra.Polyhedron[, lib])
    ChamberComplex(points::Vector{Vector{T}}[, lib])

The chambers of the chamber complex of the matrix `A` (the common refinement of the type
cones `U(A)_b` of the polytopes `{x : A x ≤ b}`), as Polyhedra.jl cones in the space of
right-hand sides `b`, by İsmail Tapan (MinkowskiDecomposition): starting from the type cone of
`b` (without `b`, one is chosen), the walk crosses each facet of a computed cone and adds the
type cone found there unless it lies inside a computed one; cones contained in others are
dropped at the end. A polytope (Polyhedra.jl, or the convex hull of `points`) gives its facet
system `(A, b)`. [`chamber_complex`](@ref) is the same on alcyon's `Polytope`, returning
alcyon `Polyhedron`s.
"""
function ChamberComplex(A::Matrix{<:Real}, b::Vector{<:Real}, lib::Polyhedra.Library=DefaultLib)
    @info "Computing for\nA: $A\nb: $b"
    uab = BuildCleanUAb(A, b, lib)
    cones = Polyhedra.Polyhedron[]
    # compute chambers
    ChamberComplex(A, uab, cones, lib)
    @debug "before clear $(size(cones,1)) chamber found"
    # clear non-top dimensional cones
    relations = Pair{Int,Int}[]
    for i in eachindex(cones)
        for j in eachindex(cones)
            if i != j
                if IsInsideAnotherCone(cones[i], cones[j])
                    @debug "Cone $i inside cone $j"
                    push!(relations, i => j)
                end
            end
        end
    end
    rootIndices = Int[]
    for i in eachindex(cones)
        found = false
        for rel in relations
            if rel[1] == i
                found = true
            end
        end
        if !found
            push!(rootIndices, i)
        end
    end
    @debug "after clear $(size(rootIndices,1)) chamber found"
    return cones[rootIndices]
end

function ChamberComplex(A::Matrix{<:Real}, lib::Polyhedra.Library=DefaultLib)
    dim = size(A, 2)
    bs = Vector[]
    push!(bs, A * convert(Polyhedra.Array{Rational}, zeros(dim)))
    for i = 1:dim
        point = convert(Polyhedra.Array{Rational}, zeros(dim))
        point[i] = 1
        b = A * point
        push!(bs, convert(Polyhedra.Array{Rational}, b))
    end
    b = (max.(bs...) + max.(bs[1], bs[2]) + max.(bs[1], bs[3])) .+ 10
    return ChamberComplex(A, b, lib)
end

function ChamberComplex(poly::Polyhedra.Polyhedron, lib::Polyhedra.Library=DefaultLib)
    removehredundancy!(poly)
    halfspaces = collect(Polyhedra.allhalfspaces(poly))
    AT = typeof(first(first(halfspaces).a))
    T = typeof(first(halfspaces).β)
    dim = Polyhedra.fulldim(poly)
    m = size(halfspaces, 1)
    A = Matrix{AT}(undef, m, dim)
    b = Vector{T}(undef, m)
    for i = 1:m
        halfspace = halfspaces[i]
        A[i, :] = halfspace.a
        b[i] = halfspace.β
    end
    return ChamberComplex(A, b, lib)
end

function ChamberComplex(points::Vector{Vector{T}}, lib::Polyhedra.Library=DefaultLib) where {T<:Real}
    poly = Polyhedra.polyhedron(Polyhedra.convexhull(points...), lib)
    return ChamberComplex(poly, lib)
end

# =============================================================================================
# U(A), the basis cones and the chamber of b; the chamber complex by subsets of basis cones
# (XLVII-47; from packages/Geometry/minkowski_alternatives.jl, clean-up of 2026, original
# author XLVII-47, alcyon-lab branch minkDecomp, MinkowskiDecomposition.jl / MinDecompChamber.jl /
# ChamberComplex.jl)
# =============================================================================================

# createU of XLVII-47 (MinkowskiDecomposition.jl): U(A) = {b ∈ R^m : P_b ≠ ∅}, the support of
# the chamber complex, as the halfspaces -r·b ≤ 0 for the rays r of ker(Aᵀ) ∩ R^m_+ (Farkas).
# The same cone as `BuildUACone` (type_cones.jl), but from the subspace ker(Aᵀ) itself
# (lines), not from the conic hull of a basis of it.
function _feasibility_cone(A::AbstractMatrix, lib::Polyhedra.Library = DefaultLib)
    m = size(A, 1)
    E = Matrix{Rational{BigInt}}(LinearAlgebra.I, m, m)
    orthant = Polyhedra.polyhedron(Polyhedra.vrep([Polyhedra.Ray(E[i, :]) for i in 1:m]), lib)
    posker = Polyhedra.intersect(orthant, _left_kernel_polyhedron(A, lib))
    R = [-collect(Polyhedra.coord(r)) for r in Polyhedra.rays(posker)]
    isempty(R) && return _polyhedra_whole_space(m, lib)
    H = permutedims(reduce(hcat, R))
    return Polyhedra.polyhedron(Polyhedra.hrep(H, zeros(eltype(H), size(H, 1))), lib)
end

# the basis cone C_S = {A t + s : s ≥ 0, s_i = 0 for i ∈ S} ⊆ R^m of the right-hand sides b for
# which the rows S can be tight at a point of {x : A x ≤ b} (XLVII-47: `vrep(Acolums,
# find_Is(S, m))`, the lines spanned by the columns of A and the rays e_i, i ∉ S; the zero rays
# of find_Is for i ∈ S are left out)
function _basis_cone(A::AbstractMatrix, S, lib::Polyhedra.Library)
    m, d = size(A)
    E = Matrix{Rational{BigInt}}(LinearAlgebra.I, m, m)
    ls = [Polyhedra.Line(Rational{BigInt}.(A[:, j])) for j in 1:d]
    rs = [Polyhedra.Ray(E[:, i]) for i in 1:m if !(i in S)]
    return Polyhedra.polyhedron(Polyhedra.vrep(ls, rs), lib)
end

function _check_full_column_rank(A::AbstractMatrix)
    _rank(_exact_matrix(A)) == size(A, 2) ||
        throw(ArgumentError("the matrix A is not of full column rank (the basis cones of the chamber complex need it)"))
end

# Chamber of XLVII-47 (MinDecompChamber.jl): the chamber of b in the chamber complex of A,
# U(A) ∩ ⋂ {C_S : |S| = d, b ∈ C_S} (the intersection of all basis cones containing b), whose
# rays are those of the type cone U(A)_b (the `:chamber` method of the Minkowski
# decomposition, `_type_cone_by` in type_cones.jl)
function _chamber_of(A::AbstractMatrix, b::AbstractVector, lib::Polyhedra.Library)
    m, d = size(A)
    _check_full_column_rank(A)
    chamber = _feasibility_cone(A, lib)
    for S in IterTools.subsets(1:m, d)
        CS = _basis_cone(A, S, lib)
        if _polyhedra_in(b, CS)
            chamber = Polyhedra.intersect(chamber, CS)
        end
    end
    removehredundancy!(chamber)
    return chamber
end

# CheckR of XLVII-47 (ChamberComplex.jl): every ray r gives a polytope {x : A x ≤ r} of
# positive dimension (no rays: false)
function _check_cell_rays(A::AbstractMatrix, R, lib::Polyhedra.Library)
    isempty(R) && return false
    for r in R
        q = Polyhedra.polyhedron(Polyhedra.hrep(A, collect(Polyhedra.coord(r))), lib)
        Polyhedra.dim(q) <= 0 && return false
    end
    return true
end

# helper / powerset_f of XLVII-47: the intersections K of the subsets of the cones L (depth
# first, in lexicographic order of the index subsets; a branch is cut when K ∩ ker(Aᵀ) is {0});
# every K ∩ ker(Aᵀ) whose rays pass CheckR is stored by dimension in `found`. As in XLVII-47's
# helper, the subset of all the cones is not visited (`noutput + 1 == last` stops).
function _chamber_complex_subsets!(found::Dict{Int,Vector{Any}}, L, first::Int, last::Int, noutput::Int,
                                   inter, kernel, A, lib)
    first == last + 1 && return
    noutput + 1 == last && return
    for i in first:last
        K = inter === nothing ? L[i] : Polyhedra.intersect(inter, L[i])
        KK = Polyhedra.intersect(K, kernel)
        k = Polyhedra.dim(KK)
        k == 0 && continue
        if _check_cell_rays(A, collect(Polyhedra.rays(K)), lib)
            push!(get!(found, k, Any[]), KK)
        end
        _chamber_complex_subsets!(found, L, i + 1, last, noutput + 1, K, kernel, A, lib)
    end
end

# `last` of XLVII-47: of a list of cones, the minimal ones (a cone containing another one of the
# list is dropped; of equal cones one is kept)
function _minimal_cells(cells::AbstractVector)
    C = Any[c for c in cells]
    keep = trues(length(C))
    for i in eachindex(C)
        keep[i] || continue
        for j in eachindex(C)
            (i == j || !keep[j]) && continue
            _polyhedron_issubset(C[i], C[j]) && (keep[j] = false)
        end
    end
    return C[keep]
end

# ChamberComplex of XLVII-47: the cones C_S of all d-subsets S of the rows, all intersections of
# subsets of them cut with ker(Aᵀ), and of each dimension the minimal ones
function _chamber_complex_subsets(A::AbstractMatrix, lib::Polyhedra.Library)
    m, d = size(A)
    _check_full_column_rank(A)
    cones = [_basis_cone(A, S, lib) for S in IterTools.subsets(1:m, d)]
    found = Dict{Int,Vector{Any}}()
    _chamber_complex_subsets!(found, cones, 1, length(cones), 0, nothing, _left_kernel_polyhedron(A, lib), A, lib)
    cells = Polyhedra.Polyhedron[]
    for k in sort!(collect(keys(found)))
        append!(cells, _minimal_cells(found[k]))
    end
    return cells
end

# =============================================================================================
# alcyon's types (consolidation step 3)
# =============================================================================================

"""
    chamber_complex(A::AbstractMatrix; lib = DefaultLib, method = :walk) -> Vector{Polyhedron}
    chamber_complex(A::AbstractMatrix, b::AbstractVector; lib = DefaultLib)
    chamber_complex(P::Polytope; lib = library(P), method = :walk)

The chamber complex of the matrix A ∈ Z^{m×d}: cones (chambers) in the space R^m of right-hand
sides b that subdivide the cone U(A) of the b for which A x ≤ b is feasible, b and b' in the
same chamber when they lie in the same basis cones `C_S = {A t + s : s ≥ 0, s_i = 0 for i ∈ S}`
(S a set of d rows of A). Its full-dimensional chambers are the type cones U(A)_b of the
polytopes `{x : A x ≤ b}` (the chamber complex is their common refinement). For a
full-dimensional polytope P, A is its integral facet normals (and b its right-hand side). Each
chamber is returned as an alcyon Polyhedron (a cone with vertex 0). `method` chooses the
algorithm:

- `:walk` (the default; `ChamberComplex` of MinkowskiDecomposition, İsmail Tapan): starting
  from the type cone U(A)_b of b (without b, one is chosen; the rays that only produce
  translations are removed, `BuildCleanUAb`), the walk crosses each facet of a computed cone
  and adds the type cone found there unless it lies in a computed one; cones contained in
  others are dropped at the end. It returns the full-dimensional chambers, in R^m (with the
  lineality space `A t` of the type cones). (For the unit square this is one 2-dimensional cone
  in R^4; the walk reproduces the original algorithm, whose completeness was not checked
  independently.)
- `:subsets` (for `P` or `A`, not with a given `b`; XLVII-47, alcyon-lab branch minkDecomp):
  the basis cones C_S of all d-subsets S of the rows of A (A of full column rank), the
  intersections of all subsets of them (depth first, a branch is cut when the intersection
  meets ker(Aᵀ) only in 0), each cut with ker(Aᵀ) (the lineality space `A t` is factored out)
  and kept when every ray r gives a polytope `{x : A x ≤ r}` of positive dimension, and of each
  dimension the minimal cones. It returns cells of every dimension, as cones in the subspace
  ker(Aᵀ) of R^m, and visits up to 2^C(m, d) subsets: for small A only.

The Minkowski decomposition uses the chamber of b: `minkowski_decomposition(P; method =
:chamber)` (see [`minkowski_decomposition`](@ref)).
"""
function chamber_complex(P::Polytope; lib::Polyhedra.Library=library(P), method::Symbol=:walk)
    A, b = _polytope_facet_input(P, "the chamber complex")   # polyhedra.jl
    method === :subsets && return chamber_complex(A; lib, method)
    method === :walk || throw(ArgumentError("unknown method $(repr(method)) of the chamber complex (:walk or :subsets)"))
    return chamber_complex(A, b; lib)
end
chamber_complex(A::AbstractMatrix, b::AbstractVector; lib::Polyhedra.Library=DefaultLib) =
    [Polyhedron(c; lib) for c in ChamberComplex(Matrix(A), Vector(b), lib)]
function chamber_complex(A::AbstractMatrix; lib::Polyhedra.Library=DefaultLib, method::Symbol=:walk)
    method === :subsets && return [Polyhedron(c; lib) for c in _chamber_complex_subsets(Matrix(A), lib)]
    method === :walk || throw(ArgumentError("unknown method $(repr(method)) of the chamber complex (:walk or :subsets)"))
    return [Polyhedron(c; lib) for c in ChamberComplex(Matrix(A), lib)]
end
