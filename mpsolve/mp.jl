using MPSolve
import Base: complex
using Base.GMP: Limb
using Base.MPFR: MPFRRoundingMode, MPFRRoundNearest
using Oscar

include("../julia/benchmark/dataset/DataSet.jl")

dsPath = "julia/results/ds/ds.json"
dict = DataSet.readJSONData(dsPath)

degree = 10
bitSize = 50
cluster = "$degree-$(bitSize)"
type = "mig"
cls = DataSet.getCluster(dict, type, cluster)
cfs = DataSet.parsePolynomial(cls[1])

_precision = 10
(roots, rad) = mps_roots(cfs, _precision);

println("coeffs: ", cfs)
println("\n Roots MPSolve:")
for root in roots
    println(root)
end

R, x = PolynomialRing(QQ, "x")
rootsOscar = Oscar.roots(R(cfs), QQBar)
println("\n Roots Oscar:")
for root in rootsOscar
    println(root)
end