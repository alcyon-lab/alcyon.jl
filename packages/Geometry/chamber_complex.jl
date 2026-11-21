# The chamber complex of a matrix A: the common refinement of the type cones U(A)_b of the
# polytopes {x : A x ≤ b}, as cones in the space of right-hand sides b.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin:
#  - İsmail Tapan, MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition,
#    GPL-3.0: this file is distributed under the GPL-3.0, see
#    packages/Geometry/MinkowskiDecomposition/LICENSE): src/ChamberComplex.jl (this file is that
#    one, moved with git mv). Uses BuildUAb (minkowski_decomposition.jl), BuildPolyhedraPolytope
#    (polyhedra_backend.jl) and the cone helpers of src/Helpers.jl (cones.jl).
#  - Consolidation step 3 (2026): `chamber_complex` for alcyon's Polytope / matrices, returning
#    alcyon Polyhedra.
#
# An alternative implementation of the chamber complex (XLVII-47, alcyon-lab minkDecomp
# branch; needs Oscar, not loaded) is in packages/Geometry/alternatives/.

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
# alcyon's types (consolidation step 3)
# =============================================================================================

"""
    chamber_complex(P::Polytope; lib = library(P)) -> Vector{Polyhedron}
    chamber_complex(A::AbstractMatrix, b::AbstractVector; lib = DefaultLib)
    chamber_complex(A::AbstractMatrix; lib = DefaultLib)

The chambers computed by `ChamberComplex` (MinkowskiDecomposition, İsmail Tapan) for the
integral facet normals A of P (and its right-hand side b; without b a b is chosen): cones in the
space R^m of right-hand sides. Starting from the type cone U(A)_b of b (with the rays that only
produce translations removed, `BuildCleanUAb`), the walk crosses each facet of a computed cone
and adds the type cone found there unless it lies in a computed one; cones contained in others
are dropped at the end. Each chamber is returned as an alcyon Polyhedron (a cone with vertex 0).
(For the unit square this is one 2-dimensional cone in R^4; the walk reproduces the original
algorithm, whose completeness was not checked independently.)
"""
function chamber_complex(P::Polytope; lib::Polyhedra.Library=library(P))
    A, b = _type_cone_input(P, "the chamber complex")   # minkowski_decomposition.jl
    return chamber_complex(A, b; lib)
end
chamber_complex(A::AbstractMatrix, b::AbstractVector; lib::Polyhedra.Library=DefaultLib) =
    [Polyhedron(c; lib) for c in ChamberComplex(Matrix(A), Vector(b), lib)]
chamber_complex(A::AbstractMatrix; lib::Polyhedra.Library=DefaultLib) =
    [Polyhedron(c; lib) for c in ChamberComplex(Matrix(A), lib)]
