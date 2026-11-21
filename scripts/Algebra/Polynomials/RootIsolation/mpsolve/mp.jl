# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation), mpsolve/mp.jl.
using MPSolve
import Base: complex
using Base.GMP: Limb
using Base.MPFR: MPFRRoundingMode, MPFRRoundNearest
using Oscar

include("../../../../../data/rootisolation/generators/DataSet.jl")   # consolidation step 2: moved

dsPath = joinpath(DataSet.DATADIR, "julia", "results", "ds", "ds.json")
dict = DataSet.readJSONData(dsPath)

degree = 10
bitSize = 50
cluster = "$degree-$(bitSize)"
type = "mig"
cls = DataSet.getCluster(dict, type, cluster)
cfs = DataSet.parsePolynomial(cls[1])

println(cfs)


#=
R, x = PolynomialRing(QQ, "x")
rootsOscar = Oscar.roots(R(cfs), QQBar)
println("\n Roots Oscar:")
for root in rootsOscar
    println(root)
end=#