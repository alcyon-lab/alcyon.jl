module MinkowskiDecomposition

include("MinkowskiDecompositionPolyhedra.jl")


function MinkowskiSummands(A::Matrix{Int}, b::Vector{Rational})
    return MinkowskiDecompositionPolyhedra.MinkowskiSummandsPolyhedra(A, b)
end

function Demo1()
    A = [
        [1 0]
        [-1 0]
        [1 1]
        [0 -1]
        [-1 1]
    ]
    b = convert(Array{Rational}, [6, -2, 11, -1, 3])
    MinkowskiDecompositionPolyhedra.VisualizeDecomposition(A, b)
end

function Demo2()
    A = [
        [0 1]
        [-1 -1]
        [-1 0]
        [0 -1]
        [1 0]
        [1 1]
    ]
    b = convert(Array{Rational}, [2, 1, 1, 1, 2, 3])
    MinkowskiDecompositionPolyhedra.VisualizeDecomposition(A, b)
end

function Demo3()
    A = [
        [0 1 1]
        [1 0 1]
        [1 0 0]
        [0 1 0]
        [0 0 -1]
        [0 0 1]
        [0 -1 0]
        [0 -1 1]
        [-1 0 0]
        [-1 0 1]
    ]
    b = convert(Array{Rational}, [4, 4, 3, 3, 0, 2, 0, 1, 0, 1])
    MinkowskiDecompositionPolyhedra.VisualizeDecomposition(A, b)
end

end