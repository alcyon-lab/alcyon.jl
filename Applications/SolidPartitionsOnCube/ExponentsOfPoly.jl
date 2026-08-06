#Finds coefficients of the polynomial
#If we used points (2^i,3^i,...) to find the values, use method=="Primes"
#Else, provide the points (p1,p2,...) used to find the values in list A
using Nemo
using Primes

function exponents_of_poly(l,nvars)
    A=[nextprime(1,i) for i in 1:nvars]
    t=length(l)-1
    G,p=polynomial_ring(Nemo.QQ,:p)
    L=sum([l[i]*p^(i-1) for i in 1:t+1])
    #println("The polynomial L is: ",L)
    mis=roots(L)
    #println("The integer roots of the polynomial are: ",mis)
    Exp=[Primes.factor(BigInt(numerator(i))) for i in mis]
    Exponents=[Exp[i][A[j]] for i in 1:t, j in 1:nvars ]
    #println("The exponents are: ",Exponents)
    return mis, Exponents
end