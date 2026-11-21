# Minkowski decomposition of polytopes: all Minkowski summands of an integral polytope
# P = {x : A x ≤ b}, from the rays of its type cone U(A)_b.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin:
#  - İsmail Tapan, MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition,
#    GPL-3.0: this file is distributed under the GPL-3.0, see
#    packages/Geometry/MinkowskiDecomposition/LICENSE; report, presentations and documentation
#    in that folder): src/MinkowskiDecompositionPolyhedra.jl (this file is that one, moved with
#    git mv) and src/MinkowskiDecomposition.jl (the module file: CalculateSummands and the
#    VisualizeDecomposition stub, merged below; the module itself is now the deprecated alias
#    alcyon.Geometry.MinkowskiDecomposition, see Geometry.jl). The helpers of src/Helpers.jl
#    are in polyhedra_backend.jl, the chamber complex (src/ChamberComplex.jl) in
#    chamber_complex.jl. `DefaultLib` moved to polyhedra_backend.jl.
#  - Consolidation step 3 (2026): fixed the UndefKeywordError(:tol) of every CalculateSummands
#    call (GetEnclosingHyperPlaneIndices); methods for alcyon's Polytope and for Polyhedra.jl
#    polyhedra; `minkowski_decomposition`, `indecomposable_summands`, `isdecomposable`.
#
# The algorithm works with Polyhedra.jl polyhedra built with the library `lib` (default
# DefaultLib = CDDLib.Library(:exact)); the alcyon-level functions at the end of the file
# convert from and to alcyon's Polytope.

export CalculateSummands, VisualizeDecomposition,
    minkowski_decomposition, indecomposable_summands, isdecomposable

# DefaultLib (from this file): see polyhedra_backend.jl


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

"""
    GetRaysOfKernel(At::Polyhedra.Matrix{<:Real})

Get rays of ker(A)

# Arguments
- `At::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{d×m}`` a matrix whose row vectors ``a_i ∈ Z^m``
"""
function GetRaysOfKernel(At::Polyhedra.Matrix{<:Real})
    return convert(Array{Array{Rational}}, collect(eachcol(nullspacex(At))))
end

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

"""
    BuildUACone(A::Polyhedra.Matrix{<:Real}, [lib::Polyhedra.Library=DefaultLib])

Build U(A) cone that is explained in the paper from ``A ∈ Z^{d×m}``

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


"""
    CalculateLambdas(bs::Polyhedra.Vector{<:Polyhedra.Array{<:Real}}, b::Polyhedra.Vector{<:Real})

Write b as a linear combination of bs, return the coefficients as bs.

# Arguments
- `bs::Polyhedra.Vector{<:Polyhedra.Array{<:Real}}`: b vectors of summand polytopes
- `b::Polyhedra.Vector{<:Real}`: b vector of the input polytope
"""
function CalculateLambdas(bs::Polyhedra.Vector{<:Polyhedra.Array{<:Real}}, b::Polyhedra.Vector{<:Real})
    bsM = Matrix{Rational}(undef, size(bs, 1), size(bs[1], 1))
    for i in eachindex(bs)
        bsM[i, :] = bs[i]
    end
    bsMT = collect(transpose(bsM))
    # TODO: \ gives results in float, implement something that gives results in Rational
    # return SolveRationalSystem(bsMT, b)
    return bsMT \ b
end

"""
    BuildSummandsFromUAb(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, UAb::Polyhedra.Polyhedron, [lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false])

Build the summands from the computed ``U(A)_b`` cone. It adds the 0 dimensioned summands and calculate the scales of the summands so that the sum of the result gives the input summand if `ignoreScaling` is false.

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{Rational}`: ``b ∈ R^m``, b vector of the input polytope
- `UAb::Polyhedra.Polyhedron`: ``U(A)_b`` cone
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl

# Keyword Arguments
- `ignoreScaling::Bool=false`: option to ignore scaling calculations and adding 0 dimensioned summands
"""
function BuildSummandsFromUAb(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, UAb::Polyhedra.Polyhedron, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false)
    bP = b
    Bs = Array{Rational}[]
    # Handle point summands
    dim = size(A, 2)
    if !ignoreScaling
        for i = 1:dim
            point = convert(Polyhedra.Array{Rational}, zeros(dim))
            point[i] = 1
            b = A * point
            push!(Bs, convert(Polyhedra.Array{Rational}, b))
        end
    end
    for ray in Polyhedra.rays(UAb)
        poly = BuildPolyhedraPolytope(A, convert(Array{Rational}, ray.a), lib)
        pts = collect(points(poly))
        numerators = Int[]
        denominators = Int[]
        b = ray.a - A * (pts[1])
        poly = BuildPolyhedraPolytope(A, convert(Array{Rational}, b), lib)
        pts = points(poly)
        for point in pts
            for i in point
                if i isa Rational
                    push!(numerators, numerator(i))
                    push!(denominators, denominator(i))
                else
                    r_i = rationalize(i)
                    push!(numerators, numerator(r_i))
                    push!(denominators, denominator(r_i))
                end
            end
        end
        gcdn = gcd(numerators)
        li = lcm(denominators) / gcdn
        b = collect(map((i) -> li * i, convert(Array{Rational}, b)))
        push!(Bs, b)
    end
    if ignoreScaling
        lambdas = fill(1 // 1, size(Bs, 1))
    else
        lambdas = CalculateLambdas(Bs, bP)
    end
    summands = Polyhedra.Polyhedron[]
    for i in eachindex(Bs)
        b = Bs[i]
        if lambdas[i] isa Rational
            lambda = lambdas[i]
        else
            lambda = rationalize(Int32, lambdas[i])
        end
        if lambda != 0
            summand = BuildPolyhedraPolytope(A, lambda * b, lib)
            if !Polyhedra.isempty(summand)
                push!(summands, summand)
            end
        end
    end
    return summands
end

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

"""
    CalculateSumOfSummands(summands::Array{Polyhedra.Polyhedron}, [lib::Polyhedra.Library=DefaultLib])

Compute the sum of the given polytopes, the result has no redundancy.

# Arguments
- `summands::Array{Polyhedra.Polyhedron}`: summand polytope list
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl
"""
function CalculateSumOfSummands(summands::Array{Polyhedra.Polyhedron}, lib::Polyhedra.Library=DefaultLib)
    return Polyhedra.polyhedron(hrep(sum(summands)), lib)
end

# =============================================================================================
# from MinkowskiDecomposition (İsmail Tapan), src/MinkowskiDecomposition.jl (the module file)
# =============================================================================================

"""
    CalculateSummands(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, [lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=true])

Compute all Minkowski Decompositions of a given, integral d-dimensional polytope ``P = {x ∈ R^d : Ax ≤ b}``

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{<:Real}`: ``b ∈ R^m``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl

# Keyword Arguments
- `ignoreScaling::Bool=false`: option to ignore scaling calculations and adding 0 dimensioned summands

Also (consolidation step 3): `CalculateSummands(p::Polyhedra.Polyhedron[, lib])` (a full-dimensional
Polyhedra.jl polytope) and `CalculateSummands(P::Polytope; lib, ignoreScaling)` (alcyon's
Polytope; the summands are then Polytopes).
"""
function CalculateSummands(A::Matrix{<:Real}, b::Vector{<:Real}, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false)
    uab = BuildUAb(A, b, lib, ignoreScaling=ignoreScaling)
    summands = BuildSummandsFromUAb(A, b, uab, lib, ignoreScaling=ignoreScaling)
    return summands
end

"""
    VisualizeDecomposition(summands::Array{Polyhedra.Polyhedron}, [lib::Polyhedra.Library=DefaultLib])

Deprecated (consolidation step 5; all visualization is in alcyon.Visualization): use
`alcyon.Visualization.visualize(alcyon.Visualization.decomposition_drawing(A, b, lib; ignoreScaling))`
(with `using GLMakie` next to alcyon for the figure). The method forwards there: without a
plotting backend it returns the drawing data (a `DecompositionDrawing`), with GLMakie loaded
(package extension AlcyonGLMakieExt) the figure. Original documentation (İsmail Tapan):

Calculate the summands and plot them using Makie.jl. It only works for 2d and 3d polytopes.
The result figure is contains the input polytope, summand polytopes and the sum of the summands.

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d`` where ``d <= 4``
- `b::Polyhedra.Vector{<:Real}`: ``b ∈ R^m``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl

# Keyword Arguments
- `ignoreScaling::Bool=false`: option to ignore scaling calculations and adding 0 dimensioned summands
"""
function VisualizeDecomposition end
# alcyon integration: the method was the Makie plotting of ext/AlcyonGLMakieExt.jl (available
# after `using GLMakie`); since consolidation step 5 it is the deprecated forwarding method
# defined in packages/Visualization/minkowski_decomposition.jl. (The comment is below the
# definition: a comment between a docstring and its definition detaches the docstring.)

# =============================================================================================
# alcyon's Polytope and Polyhedra.jl polyhedra (consolidation step 3)
# =============================================================================================

# The input (A, b) of the type-cone algorithms (CalculateSummands, ChamberComplex) for a
# full-dimensional polytope P: its integral facet system (`_integral_facet_system`,
# polyhedra.jl; until the concept-placement pass this function computed it itself, as
# `_integral_facet_system`), narrowed to Matrix{Int} and Vector{Int} or Vector{Rational{Int}}.
# `what` names the algorithm in the error messages.
function _type_cone_input(P::HVPolyhedron, what::AbstractString = "the Minkowski decomposition")
    isbounded(P) || throw(ArgumentError("$(what) needs a polytope"))
    dim(P) == ambient_dimension(P) || throw(ArgumentError(
        "$(what) needs a full-dimensional polytope (dimension $(dim(P)) in R^$(ambient_dimension(P)))"))
    A, rhs = _integral_facet_system(P)
    b = all(isinteger, rhs) ? Vector{Int}(rhs) : Vector{Rational{Int}}(rhs)
    return Matrix{Int}(A), b
end

_type_cone_input(p::Polyhedra.Polyhedron, what::AbstractString = "the Minkowski decomposition") =
    _type_cone_input(Polytope(p), what)

CalculateSummands(p::Polyhedra.Polyhedron, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false) =
    CalculateSummands(_type_cone_input(p)..., lib; ignoreScaling=ignoreScaling)

function CalculateSummands(P::Polytope; lib::Polyhedra.Library=library(P), ignoreScaling::Bool=false)
    summands = CalculateSummands(_type_cone_input(P)..., lib; ignoreScaling=ignoreScaling)
    return [Polytope(s) for s in summands]
end

"""
    minkowski_decomposition(P::Polytope; lib = library(P)) -> Vector{Polytope}

A Minkowski decomposition of the full-dimensional polytope P: polytopes whose Minkowski sum is
P (`sum(minkowski_decomposition(P)) == P`). They are the indecomposable summands (the rays of
the type cone U(A)_b) scaled to fit, together with the translations (points) needed; computed
by `CalculateSummands` (MinkowskiDecomposition, İsmail Tapan).
"""
minkowski_decomposition(P::Polytope; lib::Polyhedra.Library=library(P)) = CalculateSummands(P; lib)

"""
    indecomposable_summands(P::Polytope; lib = library(P)) -> Vector{Polytope}

The Minkowski indecomposable summands of the full-dimensional polytope P, up to translation and
dilation: one polytope of positive dimension for each ray of the type cone U(A)_b (the
indecomposable summands of P are segments and triangles in the plane). Every Minkowski summand
of P is a sum of dilates of these, e.g. a hexagon with three pairs of parallel edges has the
three segments and the two triangles as indecomposable summands (it is the sum of the three
segments, and also of the two triangles).
"""
function indecomposable_summands(P::Polytope; lib::Polyhedra.Library=library(P))
    return [S for S in CalculateSummands(P; lib, ignoreScaling=true) if dim(S) > 0]
end

"""
    isdecomposable(P::Polytope; lib = library(P))

Whether the full-dimensional polytope P is a Minkowski sum of polytopes that are not dilates
and translates of P (whether it has more than one indecomposable summand).
"""
isdecomposable(P::Polytope; lib::Polyhedra.Library=library(P)) = length(indecomposable_summands(P; lib)) > 1
