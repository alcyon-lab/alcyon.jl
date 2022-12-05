module MinkowskiDecomposition

include("MinkowskiDecompositionPolyhedra.jl")


function MinkowskiSummands(A::Polyhedra.Matrix{Int}, b::Polyhedra.Vector{Rational})
    return MinkowskiDecompositionPolyhedra.MinkowskiSummandsPolyhedra(A, b)
end

end