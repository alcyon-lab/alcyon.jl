# Minkowski decomposition of polytopes: all Minkowski summands of an integral polytope
# P = {x : A x ≤ b}, from the rays of its type cone U(A)_b.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin:
#  - İsmail Tapan, MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition;
#    the report, presentations and standalone docs remain in the history of the merged
#    repository, tag merged-layout): src/MinkowskiDecompositionPolyhedra.jl (this file is that one, moved with
#    git mv) and src/MinkowskiDecomposition.jl (the module file: CalculateSummands and the
#    VisualizeDecomposition stub, merged below; the module itself is now the deprecated alias
#    alcyon.Geometry.MinkowskiDecomposition, see Geometry.jl). The helpers of src/Helpers.jl
#    are in polyhedra_backend.jl (since the concept-placement pass in cones.jl), the chamber complex (src/ChamberComplex.jl) in
#    chamber_complex.jl. `DefaultLib` moved to polyhedra_backend.jl, and so did
#    `BuildPolyhedraPolytope` and `BuildHyperPlanesAndHalfSpaces` in the concept-placement pass.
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


# BuildPolyhedraPolytope, BuildHyperPlanesAndHalfSpaces (from this file): Polyhedra.jl
# polyhedra and hyperplanes from A x ≤ b, in polyhedra_backend.jl since the concept-placement
# pass. The type cone U(A)_b (BuildUAb) and the cone U(A) (BuildUACone) with their helpers
# (GetRaysOfKernel, BuildOrthantCone, GetAllFacesOfPolytope, GetEnclosingHyperPlaneIndices) are
# in type_cones.jl since the same pass: the chamber complex uses them as well.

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
    CalculateSummands(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, [lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=true, method::Symbol=:type_cone])

Compute all Minkowski Decompositions of a given, integral d-dimensional polytope ``P = {x ∈ R^d : Ax ≤ b}``

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{<:Real}`: ``b ∈ R^m``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl

# Keyword Arguments
- `ignoreScaling::Bool=false`: option to ignore scaling calculations and adding 0 dimensioned summands
- `method::Symbol=:type_cone` (alcyon, clean-up of 2026): how the type cone ``U(A)_b`` is
  computed: `:type_cone` (İsmail Tapan's `BuildUAb`, from the vertices), `:normal_fan` or
  `:chamber` (XLVII-47's alternatives, minkowski_alternatives.jl); see
  [`minkowski_decomposition`](@ref).

Also (consolidation step 3): `CalculateSummands(p::Polyhedra.Polyhedron[, lib])` (a full-dimensional
Polyhedra.jl polytope) and `CalculateSummands(P::Polytope; lib, ignoreScaling)` (alcyon's
Polytope; the summands are then Polytopes).
"""
function CalculateSummands(A::Matrix{<:Real}, b::Vector{<:Real}, lib::Polyhedra.Library=DefaultLib;
                           ignoreScaling::Bool=false, method::Symbol=:type_cone)
    uab = _type_cone_by(A, b, lib, method; ignoreScaling)   # BuildUAb for :type_cone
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

CalculateSummands(p::Polyhedra.Polyhedron, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false,
                  method::Symbol=:type_cone) =
    CalculateSummands(_type_cone_input(p)..., lib; ignoreScaling, method)

function CalculateSummands(P::Polytope; lib::Polyhedra.Library=library(P), ignoreScaling::Bool=false,
                           method::Symbol=:type_cone)
    summands = CalculateSummands(_type_cone_input(P)..., lib; ignoreScaling, method)
    return [Polytope(s) for s in summands]
end

"""
    minkowski_decomposition(P::Polytope; lib = library(P), method = :type_cone) -> Vector{Polytope}

A Minkowski decomposition of the full-dimensional polytope P: polytopes whose Minkowski sum is
P (`sum(minkowski_decomposition(P)) == P`). They are the indecomposable summands (the rays of
the type cone U(A)_b, A x ≤ b the integral facet system of P) scaled to fit, together with the
translations (points) needed; computed by `CalculateSummands` (MinkowskiDecomposition, İsmail
Tapan).

`method` chooses how the type cone U(A)_b is computed (the summands are then built from its
rays in the same way, so all methods give the same summands):

- `:type_cone` (the default): İsmail Tapan's `BuildUAb`, the intersection of U(A) with the
  cones of the right-hand sides for which each vertex of P persists;
- `:normal_fan`: XLVII-47's algorithm (alcyon-lab branch minkDecomp), the linear relations
  among the b_i under which every face of P persists, one set for each cone of the normal fan
  of P ([`normal_fan`](@ref));
- `:chamber`: XLVII-47's algorithm through the chamber complex, the intersection of U(A) with
  every basis cone `{A t + s : s ≥ 0, s_i = 0 for i ∈ S}` (`|S| = d`) that contains b, i.e. the
  chamber of b. It goes through all d-subsets of the m facets.
"""
minkowski_decomposition(P::Polytope; lib::Polyhedra.Library=library(P), method::Symbol=:type_cone) =
    CalculateSummands(P; lib, method)

"""
    indecomposable_summands(P::Polytope; lib = library(P), method = :type_cone) -> Vector{Polytope}

The Minkowski indecomposable summands of the full-dimensional polytope P, up to translation and
dilation: one polytope of positive dimension for each ray of the type cone U(A)_b (the
indecomposable summands of P are segments and triangles in the plane). Every Minkowski summand
of P is a sum of dilates of these, e.g. a hexagon with three pairs of parallel edges has the
three segments and the two triangles as indecomposable summands (it is the sum of the three
segments, and also of the two triangles). Each summand is translated to have a vertex at the
origin and scaled to a primitive integral polytope. `method` as for
[`minkowski_decomposition`](@ref).
"""
function indecomposable_summands(P::Polytope; lib::Polyhedra.Library=library(P), method::Symbol=:type_cone)
    return [S for S in CalculateSummands(P; lib, ignoreScaling=true, method) if dim(S) > 0]
end

"""
    isdecomposable(P::Polytope; lib = library(P), method = :type_cone)

Whether the full-dimensional polytope P is a Minkowski sum of polytopes that are not dilates
and translates of P (whether it has more than one indecomposable summand). `method` as for
[`minkowski_decomposition`](@ref).
"""
isdecomposable(P::Polytope; lib::Polyhedra.Library=library(P), method::Symbol=:type_cone) =
    length(indecomposable_summands(P; lib, method)) > 1
