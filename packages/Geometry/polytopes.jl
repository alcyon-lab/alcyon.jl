# Polytopes: the face lattice of alcyon's Polytope and its local structure at the vertices (the
# tangent cones); the type itself and the operations shared with Polyhedron are in polyhedra.jl.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin:
#  - Zafeirakis Zafeirakopoulos (alcyon, 2021; PO restructuring 2023): packages/Geometry/
#    Polytope.jl (this file is that one, moved with git mv): the `Polytope` skeleton (fields
#    vertices, inequalities, equations; now in polyhedra.jl, next to Polyhedron) and the stub
#    `normal_fan(P::Polytope)::PolyhedralFan` (now implemented in fans.jl).
#  - Consolidation step 3 (2026): faces and f-vector, from the vertex-facet incidences
#    computed with the Polyhedra.jl backend.
#  - Consolidation step 4 (2026): tangent_cones, written for Brion's theorem in
#    packages/Combinatorics/generating_functions.jl; moved here in the concept-placement pass
#    (2026; its helper `_primitive` replaced by `primitive_integer_vector` of alcyon.Arithmetic).

"""
    faces(P::Polytope, k) -> Vector{Polytope}

The faces of dimension `k` of the polytope P (`-1 ≤ k ≤ dim(P)`; the empty face for k = -1,
P itself for k = dim(P)), each as a Polytope given by its vertices. Computed from the
vertex-facet incidences: every face is the set of vertices on some set of facets.
"""
function faces(P::Polytope{T}, k::Integer) where {T}
    d = dim(P)
    (-1 <= k <= d) || return Polytope{T}[]
    k == -1 && return [Polytope{T}(P.n, Vector{T}[], Vector{T}[], Vector{T}[], nothing, nothing,
                                   P.lib, nothing, false, true)]
    k == d && return [P]
    V = vertices(P)
    return [_face(P, V, S) for S in _face_vertex_sets(P) if _affine_dim(V, S, P.n, T) == k]
end
faces(P::Polyhedron, k::Integer) = isbounded(P) ? faces(Polytope(P), k) :
    throw(ArgumentError("faces are only implemented for polytopes (bounded polyhedra)"))

function _face(P::Polytope{T}, V, S) where {T}
    return Polytope{T}(P.n, V[collect(S)], Vector{T}[], Vector{T}[], nothing, nothing, P.lib,
                       nothing, false, true)
end

# vertex index sets of the vertices on each facet
function _facet_vertex_sets(P::Polytope)
    V = vertices(P)
    return [BitSet(j for j in eachindex(V) if _eq(LinearAlgebra.dot(a, V[j]), β)) for (a, β) in facets(P)]
end

# the vertex sets of all non-empty proper faces: the intersections of facet vertex sets
function _face_vertex_sets(P::Polytope)
    all_vertices = BitSet(eachindex(vertices(P)))
    facet_sets = _facet_vertex_sets(P)
    found = Set{BitSet}()
    frontier = [S for S in facet_sets if !isempty(S)]
    union!(found, frontier)
    while !isempty(frontier)
        next = BitSet[]
        for S in frontier, F in facet_sets
            I = intersect(S, F)
            if !isempty(I) && I != S && !(I in found)
                push!(found, I); push!(next, I)
            end
        end
        frontier = next
    end
    delete!(found, all_vertices)
    return sort!(collect(found); by = S -> (length(S), collect(S)))
end

function _affine_dim(V, S, n, ::Type{T}) where {T}
    idx = collect(S)
    length(idx) == 1 && return 0
    dirs = [V[i] - V[idx[1]] for i in idx[2:end]]
    return _rank(_exact_matrix(_rows(dirs, n, T)))
end

"""
    f_vector(P::Polytope) -> Vector{Int}

`[f_0, f_1, ..., f_{d-1}]`: the number of faces of each dimension 0, ..., d-1 (d = dim P).
"""
function f_vector(P::Polytope{T}) where {T}
    d = dim(P)
    d <= 0 && return Int[]
    V = vertices(P)
    f = zeros(Int, d)
    for S in _face_vertex_sets(P)
        k = _affine_dim(V, S, P.n, T)
        k < d && (f[k+1] += 1)
    end
    return f
end
f_vector(P::Polyhedron) = f_vector(Polytope(P))

# =============================================================================================
# Tangent cones at the vertices
# from packages/Combinatorics/generating_functions.jl (concept-placement pass, 2026), written
# in consolidation step 4 (alcyon)
# =============================================================================================

export tangent_cones

"""
    tangent_cones(P::Polytope) -> Vector{PolyhedralCone}

The tangent cones `v + cone(edge directions)` at the vertices `v` of a full-dimensional simple
polytope `P` (`A x ≤ b` with exactly `n` tight inequalities at each vertex): simplicial cones
whose rays are the columns of `-A_I^{-1}` (`I` the tight inequalities), made primitive.
Non-simple vertices would need a triangulation of the tangent cone, which is not implemented
(an `ArgumentError`). (consolidation step 4; in alcyon.Geometry since the concept-placement
pass)
"""
function tangent_cones(P::Polytope)
    C, _ = equations(P)
    size(C, 1) == 0 || throw(ArgumentError("the polytope is not full-dimensional (it has equations)"))
    A, b = inequalities(P)
    n = size(A, 2)
    Aq = Rational{BigInt}.(A); bq = Rational{BigInt}.(b)
    cones = PolyhedralCone[]
    for v in vertices(P)
        vq = Rational{BigInt}.(v)
        I = [i for i in axes(Aq, 1) if Aq[i, :]' * vq == bq[i]]
        length(I) == n || throw(ArgumentError(
            "the vertex $v is not simple ($(length(I)) tight inequalities in dimension $n): " *
            "its tangent cone is not simplicial (triangulations are not implemented)"))
        R = -inv(Aq[I, :])
        rays = [Int.(primitive_integer_vector(R[:, j])) for j in 1:n]   # was Combinatorics._primitive
        apex = all(isinteger, vq) ? Int.(vq) : vq
        push!(cones, PolyhedralCone(rays, apex))
    end
    return cones
end
