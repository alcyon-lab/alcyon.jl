include(joinpath(@__DIR__, "methods", "BoTNemo.jl"))
using Primes
using BenchmarkTools

rf = parse_rat(joinpath(@__DIR__, "birkhoff-4.latte.rat"))
box= load_rat_blackbox(joinpath(@__DIR__, "birkhoff-4.latte.rat"))
var_names = ["x$i" for i in 0:box[2]-1]
R,x = laurent_polynomial_ring(Nemo.QQ,var_names)
g=box.honest([x[i] for i in 1:box[2]])

k=number_of_monomials_for_polynomial(rf,rf.nvars,5)
println("Number of monomials: ",k)
L=min_pol_mod_hankel(rf,rf.nvars,k)
println("Minimal polynomial: ",L)
f=exponents_of_pol(L,rf.nvars,k)
println("Generating function: ",f)

println(g==f)
