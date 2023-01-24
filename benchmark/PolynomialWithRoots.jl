module PolynomialWithRoots
using Polynomials


""" 
Creates polynomial with pair or one root
[3,1] corresponds to 3
[3,2] corresponds to sqrt(3) and -sqrt(2)
[3,3] corresponds to cuberoot(3)
"""
function getPolynomialwithARoot(root::Vector{T}) where T<:Number
    rootBase =denominator(root[2])
    r=root[1]
    coef=[-r]
    for i= 2:rootBase
        push!(coef,0)
    end
    push!(coef,1)
    return Polynomial(coef)
end
""" 
Creates single polynomial with all irrational roots
"""
function getPolynomialCoefficients(roots)
    p =Polynomial([1])
    for (i, item) in enumerate(roots)
        p= p * getPolynomialwithARoot(item)
    end
    return coeffs(p)
end

function getPolynomialwithARoot(root::T) where T<:Number
    return Polynomial([-root, 1])
end

#= function getPolynomialCoefficients(roots::Set{T}) where T<:Number
    p =Polynomial([1])
    for (i, item) in enumerate(roots)
        p= p * getPolynomialwithARoot(item)
    end
    return coeffs(p)
end =#


end