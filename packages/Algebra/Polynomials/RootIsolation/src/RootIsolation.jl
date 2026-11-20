# alcyon.Algebra.Polynomials.RootIsolation: real root isolation (Vincent / VAS continued
# fractions, Sturm sequences) by h sabri, from https://github.com/hsabri75/rootisolation.
# The upstream code is a set of scripts under julia/ (src/, Test/, benchmark/); this file
# only gathers its library modules into one alcyon submodule:
#   RootIsolation.PolynomialUtility, RootIsolation.SturmModule, RootIsolation.VincentModule
# (Sturm and Vincent each include their own copy of PolynomialUtility, as upstream does.)
#
# Not loaded: julia/src/AlgebraicNumbers/AlgebraicNumber.jl. It throws while being loaded
# (`gr= CF(() -> 1)` uses an undefined `CF`); see test/runtests.jl. The older, loadable
# version of it is in alcyon.Algebra.Polynomials.RootIsolationBranch.
module RootIsolation

include("../julia/src/PolynomialUtility/PolynomialUtility.jl")
include("../julia/src/Sturm/Sturm.jl")
include("../julia/src/Vincent/Vincent.jl")

end # module RootIsolation
