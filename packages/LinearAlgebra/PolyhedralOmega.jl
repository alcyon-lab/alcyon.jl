

function solve(S::LinearSystem{ZZ,NN})

    # MacMahon Lifting
    m,n = size(S.A)
    V = vcat(Matrix(I, sizeA[2], sizeA[2]), A)
    q = append!(zeros(Rational{ZZ}, m), -b)
    o = zeros(Bool, n)
    #macmahon_cone = (V, q, o)
    

    return false
end
 