include(joinpath(@__DIR__, "methods", "BoTNemo.jl"))
using Primes
using BenchmarkTools

# alcyon (consolidation step 4): the instances are in data/GFPolyhedraArithmetic/Code/becnhmarks/instances
rf = parse_rat(joinpath(@__DIR__, "..", "..", "..", "..", "..", "data", "GFPolyhedraArithmetic", "Code", "becnhmarks", "instances", "cube_8.ine.rat"))
# box= load_rat_blackbox(joinpath(@__DIR__, "example2.rat"))
# println(box[2])
# var_names = ["x$i" for i in 0:box[2]-1]
# R,x = laurent_polynomial_ring(Nemo.QQ,var_names)
# g=box.honest([x[i] for i in 1:box[2]])

# println(rf.nvars)
# k=@time number_of_monomials_for_polynomial(rf,rf.nvars,3)
# println("Number of monomials: ",k)
# L=@time min_pol_mod_hankel(rf,rf.nvars,k,true)
# LBM=@time min_pol_mod_bm_pol(rf,rf.nvars,k,true)
# LEE=@time min_pol_mod_bm_exteucl(rf,rf.nvars,k,true)
# println("Minimal polynomial: ",L)
# f=@time exponents_of_pol(LBM,rf.nvars,k)
# println("Generating function: ",f)

# println(g==f)
