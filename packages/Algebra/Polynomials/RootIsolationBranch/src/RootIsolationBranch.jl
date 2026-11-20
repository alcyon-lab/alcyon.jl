# alcyon.Algebra.Polynomials.RootIsolationBranch: the real root isolation code from the
# RootIsolation branch of https://gitlab.com/alcyon-lab/alcyon.jl (h sabri), an older
# version of alcyon.Algebra.Polynomials.RootIsolation. Its files keep the branch's
# relative layout (src/, Test/, benchmark/) so their relative includes still work.
# This file only gathers the library modules:
#   RootIsolationBranch.PolynomialUtility, .SturmModule, .VincentModule, .AlgebraicNumber
module RootIsolationBranch

include("PolynomialUtility/PolynomialUtility.jl")
include("Sturm/Sturm.jl")
include("Vincent/Vincent.jl")
# AlgebraicNumber.jl ends with a demo that prints; load it quietly. Its trailing demo
# helpers (printDetailed, CFRationalOperationDemo, T) land in this module.
redirect_stdout(devnull) do
    include(joinpath(@__DIR__, "AlgebraicNumbers", "AlgebraicNumber.jl"))
end

end # module RootIsolationBranch
