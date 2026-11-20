#mutable struct LinearSystem{coefficientDomain<:AlgebraicStructure, solutionDomain<:AlgebraicStructure}
struct LinearSystem{coefficientDomain,solutionDomain}
    A::Matrix{coefficientDomain}
    b::Vector{coefficientDomain}
    e::Vector{Bool}



end

function LinearSystem{coefficientDomain, solutionDomain}(A,b,e) where {coefficientDomain<:AbstractRing, solutionDomain<:AbstractMonoid}
    # For example, integer coefficients, non-negative integer solutions
return new(A,b,e)
end

# Linear Diophantine System
function LinearSystem{ZZ,NN}(A,b,e)
return new(A,b,e)
end



###############################################################################
###############################################################################
#########                       Algorithms                            #########
###############################################################################
###############################################################################

# Gaussian Elimination
function solve(S::LinearSystem{AbstractField,AbstractField}) 
    return true
end


###############################################################################
#########                  Polyhedral Omega                           #########
###############################################################################

function solve(S::LinearSystem{ZZ,NN})

    # MacMahon Lifting
    m,n = size(S.A)
    V = vcat(Matrix(I, sizeA[2], sizeA[2]), A)
    q = append!(zeros(Float64, m), -b)
    o = zeros(Bool, n)
    #macmahon_cone = (V, q, o)
    

    return false
end



# If the systemType is symbolic then create symbolic matrix.  