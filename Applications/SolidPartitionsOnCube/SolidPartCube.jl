include("CubeNumberOfMono.jl")
include("ExponentsOfPoly.jl")
include("CoefficientsOfPoly.jl")

A=[BigInt(nextprime(1,i)) for i in 1:8]
(t,l,Values)=number_of_monomials_faster(A,1,"Nemo")
println(t)
