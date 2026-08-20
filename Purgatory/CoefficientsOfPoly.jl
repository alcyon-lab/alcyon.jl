#Find the coefficients of the polynomial
#We need the first t values and the roots of the minimal polynomial od the sequence of values
using Nemo
using LinearAlgebraX

function coeffs_of_poly(Values,mis)
    t=length(mis)
    Values=Values[1:t]
    M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
    Values=-Values
    Helper=hcat(M,Values)
    ais=nullspacex(Helper)
    return ais
end

function coeffs_of_poly_nemo(Values,mis)
    t=length(mis)
    Values=Values[1:t]
    M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
    Values=-Values
    Helper=hcat(M,Values)
    M=matrix(Nemo.ZZ,t,t+1,Helper)
    ais=nullspace(M)[2]
    return ais
end
