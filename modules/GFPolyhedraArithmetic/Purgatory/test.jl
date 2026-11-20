using BenchmarkTools
include("BenorTiwari.jl")


R, (x, y,z) = polynomial_ring(Nemo.ZZ, [:x, :y, :z]);

f=256*x^14+31+25*z+x*y
k=105*x^6*z^2+101*x^3*y^4+103*x*y^3*z
#t=14 ok
#t=15 error BMK
#t=25 error Basic BM

g=x-x

#@benchmark benortiwari(f,gens(R), 10,"Basic")
#@benchmark benortiwari(f,gens(R), 10,"BM")
#@benchmark benortiwari(f,gens(R), 10,"BMK")

println(benortiwari(f,gens(R), 24,"Basic"))