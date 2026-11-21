# Drawing data of Minkowski decompositions: the polytope, its summands and their sum
# (`DecompositionDrawing`, `decomposition_drawing`), and the deprecated forwarding method of
# alcyon.Geometry.VisualizeDecomposition.
#
# Part of alcyon.Visualization (module file packages/Visualization/Visualization.jl).
# Authors and origin: İsmail Tapan, MinkowskiDecomposition
# (https://gitlab.com/ismltpn/minkowski-decomposition, GPL-3.0, see
# packages/Geometry/MinkowskiDecomposition/LICENSE): the data preparation of
# `VisualizeDecomposition` (src/MinkowskiDecomposition.jl) -- the polytope from (A, b)
# (`BuildPolyhedraPolytope`, alcyon.Geometry's polyhedra_backend.jl), `CalculateSummands`, the sum of the summands
# (`CalculateSumOfSummands`), and the rule "a summand with more than two vertices is a mesh,
# with two a line, with one a point" -- is what `decomposition_drawing` does; its GLMakie
# figure (the input at the left, the summands in a grid, the sum at the right) is in the
# package extension ext/AlcyonGLMakieExt.jl. Consolidation step 5 (2026): written on
# alcyon's Polytope and Drawing; VisualizeDecomposition (which needed GLMakie) forwards here.

"""
    DecompositionDrawing(polytope, summands, sum)

The drawing data of a Minkowski decomposition: the `polytope` (a `Drawing`), its `summands`
(a vector of `Drawing`s) and their `sum` (a `Drawing`; equal to the polytope when the
decomposition is exact). See [`decomposition_drawing`](@ref); [`svg`](@ref) lays the three
side by side, the GLMakie backend ([`visualize`](@ref)) shows them in one figure.
"""
struct DecompositionDrawing
    polytope::Drawing
    summands::Vector{Drawing}
    sum::Drawing
end

Base.length(dd::DecompositionDrawing) = length(dd.summands)
function Base.show(io::IO, dd::DecompositionDrawing)
    print(io, "DecompositionDrawing in R^", dd.polytope.dim, " (", length(dd.summands), " summands)")
end
_drawing(dd::DecompositionDrawing; kw...) = dd

"""
    decomposition_drawing(P::Polytope; lib = library(P), ignoreScaling = false)
    decomposition_drawing(A, b[, lib]; ignoreScaling = false)      # P = {x : A x ≤ b}
    decomposition_drawing(summands::AbstractVector{<:Polytope})

The Minkowski decomposition of the full-dimensional polytope `P` of the plane or of space as
drawing data: `P`, its summands (`CalculateSummands` of MinkowskiDecomposition, İsmail Tapan;
`ignoreScaling = true` gives the unscaled indecomposable summands) and their Minkowski sum. With
a list of summands, the polytope is their sum.
"""
function decomposition_drawing(P::Polytope; lib::JuliaPolyhedra.Library = Geometry.library(P),
                               ignoreScaling::Bool = false)
    summands = CalculateSummands(P; lib, ignoreScaling)
    return _decomposition_drawing(P, summands)
end

function decomposition_drawing(A::AbstractMatrix{<:Real}, b::AbstractVector{<:Real},
                               lib::JuliaPolyhedra.Library = DefaultLib; ignoreScaling::Bool = false)
    # the data preparation of VisualizeDecomposition (İsmail Tapan): the polytope {x : A x ≤ b},
    # its summands and their sum, as Polyhedra.jl polyhedra
    poly = Geometry.BuildPolyhedraPolytope(A, b, lib)
    summands = CalculateSummands(A, b, lib; ignoreScaling)
    return _decomposition_drawing(Polytope(poly), [Polytope(s) for s in summands])
end

function decomposition_drawing(summands::AbstractVector{<:Polytope})
    isempty(summands) && throw(ArgumentError("no summands"))
    return _decomposition_drawing(sum(summands), collect(summands))
end

function _decomposition_drawing(P::Polytope, summands::AbstractVector{<:Polytope})
    ambient_dimension(P) in (2, 3) || throw(ArgumentError(
        "Minkowski decompositions are drawn for polytopes of the plane and of space (this one is in R^$(ambient_dimension(P)))"))
    polytope = drawing_data(P)
    polytope = Drawing(polytope.dim; points = polytope.points, segments = polytope.segments,
                       polygons = polytope.polygons, title = "polytope", source = P)
    ds = [(d = drawing_data(S); Drawing(d.dim; points = d.points, segments = d.segments,
                                       polygons = d.polygons, title = "summand $i", source = S))
          for (i, S) in enumerate(summands)]
    s = isempty(summands) ? P : sum(summands)
    sumd = drawing_data(s)
    sumd = Drawing(sumd.dim; points = sumd.points, segments = sumd.segments,
                   polygons = sumd.polygons, title = "sum of the summands", source = s)
    return DecompositionDrawing(polytope, ds, sumd)
end

"""
    drawing_data(dd::DecompositionDrawing) -> Drawing

The summands and their sum merged into one drawing (for the backends that take a single
`Drawing`); `visualize` and `svg` take the `DecompositionDrawing` itself.
"""
drawing_data(dd::DecompositionDrawing; kw...) = merge(dd.polytope, dd.summands..., dd.sum)

# ---------------------------------------------------------------------------------------------
# alcyon.Geometry.VisualizeDecomposition: deprecated, forwards here (consolidation step 5). Its
# docstring is with the stub in packages/Geometry/minkowski_decomposition.jl.

function Geometry.VisualizeDecomposition(A::AbstractMatrix{<:Real}, b::AbstractVector{<:Real},
                                         lib::JuliaPolyhedra.Library = DefaultLib; ignoreScaling::Bool = false)
    Base.depwarn("VisualizeDecomposition(A, b) is deprecated, use alcyon.Visualization.visualize(" *
                 "alcyon.Visualization.decomposition_drawing(A, b)) (with `using GLMakie` for the figure)",
                 :VisualizeDecomposition)
    return visualize(decomposition_drawing(A, b, lib; ignoreScaling))
end
