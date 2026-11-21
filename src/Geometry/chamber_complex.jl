# The chamber complex of a matrix A ∈ Z^{m×d} (rows: facet normals): a subdivision of the cone
# U(A) ⊆ R^m of the right-hand sides b for which A x ≤ b is feasible into cones, the chambers,
# with b in one chamber when b lies in the same basis cones C_S = {A t + s : s ≥ 0, s_i = 0 for
# i ∈ S} (S a set of d rows: the b for which the rows S can be tight at a point of
# {x : A x ≤ b}); the chamber of b (the cell with b in its relative interior) is the type cone
# U(A)_b of the polytope {x : A x ≤ b}, the chamber complex the common refinement of the type
# cones. Two algorithms, `chamber_complex(A; method = :walk)` (the default) and
# `method = :subsets`.
# Contents: U(A) (`BuildUACone`, `_feasibility_cone`) and the basis cones; the chamber of b
# (`_chamber_of`, two methods: `:vertices`, U(A) cut by the relations under which each vertex of
# {x : A x ≤ b} persists, and `:basis_cones`, the intersection of the basis cones containing b;
# `_walk_chamber`, the chamber of b as the walk uses it); the walk (FindOuterFeasibleBs,
# ChamberComplex); the chamber complex by subsets of basis cones (`_chamber_complex_subsets`
# and its helpers); `chamber_complex`.
# Dependencies: only the helpers on Polyhedra.jl polyhedra of cones.jl, `BuildPolyhedraPolytope`
# and `BuildHyperPlanesAndHalfSpaces` (polyhedra_backend.jl) and `_polytope_facet_input`
# (polyhedra.jl). The chamber complex is its own topic: the type cones (type_cones.jl, loaded
# after this file) are defined through the chamber of b (`BuildUAb`, `BuildCleanUAb`, the
# `:type_cone` and `:chamber` methods of the Minkowski decomposition), not the other way round
# (layout restructure of 2026: until then the walk computed each chamber with `BuildCleanUAb`
# of type_cones.jl).
#
# Part of alcyon.Geometry (module file src/Geometry/Geometry.jl). Authors and origin:
#  - İsmail Tapan, MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition):
#    src/ChamberComplex.jl (this file is that one, moved with git mv): the walk, and
#    BuildCleanUAb (now `_walk_chamber`); from src/MinkowskiDecompositionPolyhedra.jl:
#    GetRaysOfKernel, BuildOrthantCone, BuildUACone, GetAllFacesOfPolytope,
#    GetEnclosingHyperPlaneIndices and the algorithm of BuildUAb (now `_chamber_by_vertices`).
#    These were in minkowski_decomposition.jl (and BuildCleanUAb here) until the concept-placement
#    pass gathered them in type_cones.jl; the layout restructure of 2026 moved them here, where
#    the chamber of b is defined (`BuildUAb` and `BuildCleanUAb` stay in type_cones.jl, defined
#    through it); the `tol` fix of GetEnclosingHyperPlaneIndices is from consolidation step 3.
#    The cone helpers are from src/Helpers.jl (cones.jl).
#  - Consolidation step 3 (2026): `chamber_complex` for alcyon's Polytope / matrices, returning
#    alcyon Polyhedra.
#  - XLVII-47 (git name; email mucahitucer), alcyon-lab branch minkDecomp (2022; commit
#    "MinkDecomp imp. added - ChamberComplex impl. added"): src/ChamberComplex/ChamberComplex.jl
#    (find_Is, helper, powerset_f, CheckR, last, ChamberComplex: `method = :subsets`) and the
#    U(A) and chamber of src/MinkowskiDecomp/MinkowskiDecomposition.jl (createU) and
#    MinDecompChamber.jl (find_Is, Chamber: `_chamber_of(...; method = :basis_cones)`). Ported
#    off Oscar in the clean-up of 2026 into minkowski_alternatives.jl, then (same clean-up)
#    folded into this file, type_cones.jl and cones.jl; the port: the algorithms are unchanged,
#    AbstractAlgebra's MatrixSpace / right_kernel / rref by the exact null space `nullspacex`
#    (LinearAlgebraX), Combinatorics' `powerset(1:m, d, d)` by `IterTools.subsets(1:m, d)`, the
#    Base.issubset methods on Polyhedra.jl types (type piracy) by the private
#    `_polyhedron_issubset` (cones.jl), `last` (which shadowed Base.last) by `_minimal_cells`,
#    `printf("matrix is not full rank")` (not a Julia function) by an ArgumentError, the global
#    `lib = CDDLib.Library()` by the `lib` argument (default DefaultLib, exact).

export ChamberComplex, chamber_complex

# =============================================================================================
# U(A), the basis cones and the chamber of b
# =============================================================================================

# from type_cones.jl (layout restructure of 2026; minkowski_decomposition.jl until the
# concept-placement pass), original author İsmail Tapan (MinkowskiDecomposition,
# src/MinkowskiDecompositionPolyhedra.jl)
"""
    GetRaysOfKernel(At::Polyhedra.Matrix{<:Real})

Get rays of ker(A)

# Arguments
- `At::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{d×m}`` a matrix whose row vectors ``a_i ∈ Z^m``
"""
function GetRaysOfKernel(At::Polyhedra.Matrix{<:Real})
    return convert(Array{Array{Rational}}, collect(eachcol(nullspacex(At))))
end

# from type_cones.jl (layout restructure of 2026; minkowski_decomposition.jl until the
# concept-placement pass), original author İsmail Tapan (MinkowskiDecomposition,
# src/MinkowskiDecompositionPolyhedra.jl)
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

# from type_cones.jl (layout restructure of 2026; minkowski_decomposition.jl until the
# concept-placement pass), original author İsmail Tapan (MinkowskiDecomposition,
# src/MinkowskiDecompositionPolyhedra.jl)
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


# from type_cones.jl (layout restructure of 2026; minkowski_decomposition.jl until the
# concept-placement pass), original author İsmail Tapan (MinkowskiDecomposition,
# src/MinkowskiDecompositionPolyhedra.jl)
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

# from type_cones.jl (layout restructure of 2026; minkowski_decomposition.jl until the
# concept-placement pass), original author İsmail Tapan (MinkowskiDecomposition,
# src/MinkowskiDecompositionPolyhedra.jl)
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

# createU of XLVII-47 (MinkowskiDecomposition.jl): U(A) = {b ∈ R^m : P_b ≠ ∅}, the support of
# the chamber complex, as the halfspaces -r·b ≤ 0 for the rays r of ker(Aᵀ) ∩ R^m_+ (Farkas).
# The same cone as `BuildUACone` (above), but from the subspace ker(Aᵀ) itself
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

# The chamber of b in the chamber complex of A (the cell that has b in its relative interior),
# the type cone U(A)_b of P_b = {x : A x ≤ b}, with the lineality space {A t} (the translations),
# as a Polyhedra.jl polyhedron in R^m. Two algorithms, which give the same cone (checked in the
# tests): `:vertices` (İsmail Tapan's BuildUAb, the default: U(A) cut, for each vertex v of P_b
# with tight rows I, by the right-hand sides b' for which the rows I still meet in a point, i.e.
# (b', -b'_I) ∈ U([A; -A_I])) and `:basis_cones` (XLVII-47's Chamber: U(A) ∩ ⋂ {C_S : |S| = d,
# b ∈ C_S}, which goes through all C(m, d) subsets S).
function _chamber_of(A::AbstractMatrix, b::AbstractVector, lib::Polyhedra.Library = DefaultLib;
                     method::Symbol = :vertices)
    method === :vertices && return _chamber_by_vertices(A, b, lib)
    method === :basis_cones && return _chamber_by_basis_cones(A, b, lib)
    throw(ArgumentError("unknown method $(repr(method)) of the chamber of b (:vertices or :basis_cones)"))
end

# from type_cones.jl (layout restructure of 2026: the body of BuildUAb), original author İsmail
# Tapan (MinkowskiDecomposition, src/MinkowskiDecompositionPolyhedra.jl, BuildUAb)
function _chamber_by_vertices(A::AbstractMatrix, b::AbstractVector, lib::Polyhedra.Library)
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

# Chamber of XLVII-47 (MinDecompChamber.jl), `_chamber_of` until the layout restructure of 2026
function _chamber_by_basis_cones(A::AbstractMatrix, b::AbstractVector, lib::Polyhedra.Library)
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

# BuildCleanUAb of İsmail Tapan (MinkowskiDecomposition, src/ChamberComplex.jl; type_cones.jl
# from the concept-placement pass to the layout restructure of 2026, which moved its code here):
# the chamber of b as the walk uses it, the cone spanned by the rays of the chamber of b
# (`_chamber_of`, method :vertices) whose polytope {x : A x ≤ r} is not a point (the others only
# produce translations); its lines (the translations A t) are dropped, so the cone keeps one
# representative of each ray modulo A t.
function _walk_chamber(A::Matrix{<:Real}, b::Vector{<:Real}, lib::Polyhedra.Library=DefaultLib)
    UAb = _chamber_of(A, b, lib; method = :vertices)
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
# The walk (İsmail Tapan, MinkowskiDecomposition)
# =============================================================================================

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
        newUab = _walk_chamber(A, newB, lib)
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
    uab = _walk_chamber(A, b, lib)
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
# The chamber complex by subsets of basis cones (XLVII-47; from minkowski_alternatives.jl,
# clean-up of 2026, original author XLVII-47, alcyon-lab branch minkDecomp, ChamberComplex.jl)
# =============================================================================================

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
  from the chamber of b (without b, one is chosen), the walk crosses each facet of a computed
  chamber and adds the chamber found there unless it lies in a computed one; chambers contained
  in others are dropped at the end. Each chamber is computed from a point b of it as the type
  cone U(A)_b (U(A) cut by the conditions under which each vertex of `{x : A x ≤ b}` persists),
  keeping the rays that do not only produce translations and dropping the lineality space
  `A t`, so it returns the full-dimensional chambers as pointed cones in R^m, one
  representative of each ray modulo `A t`. (For the unit square this is one 2-dimensional cone
  in R^4; the walk reproduces the original algorithm, whose completeness was not checked
  independently.)
- `:subsets` (for `P` or `A`, not with a given `b`; XLVII-47, alcyon-lab branch minkDecomp):
  the basis cones C_S of all d-subsets S of the rows of A (A of full column rank), the
  intersections of all subsets of them (depth first, a branch is cut when the intersection
  meets ker(Aᵀ) only in 0), each cut with ker(Aᵀ) (the lineality space `A t` is factored out)
  and kept when every ray r gives a polytope `{x : A x ≤ r}` of positive dimension, and of each
  dimension the minimal cones. It returns cells of every dimension, as cones in the subspace
  ker(Aᵀ) of R^m, and visits up to 2^C(m, d) subsets: for small A only.

The type cones of the Minkowski decomposition are chambers of b: `minkowski_decomposition(P)`
computes the chamber of b as the walk does, `minkowski_decomposition(P; method = :chamber)` as
the intersection of the basis cones containing b (see [`minkowski_decomposition`](@ref)).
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
