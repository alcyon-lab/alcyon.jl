module MinkowskiDecomposition

include("MinkowskiDecompositionPolyhedra.jl")


function MinkowskiSummands(A::Matrix{Int}, b::Vector{Rational})
    return MinkowskiDecompositionPolyhedra.MinkowskiSummandsPolyhedra(A, b)
end

end