# alcyon.Algebra.Polynomials: the polynomial subpackages of alcyon (packages/Algebra/Polynomials).
# Included from src/Algebra.jl.
#
# This submodule has the same name as the Polynomials.jl package. That is not a clash:
# an absolute `using Polynomials` inside the nested modules below (RootIsolation, ...)
# always goes through the package loader and gets the external package. Only code that
# refers to the bare name `Polynomials` inside alcyon.Algebra itself sees this submodule.
module Polynomials

include("SLV/src/SLV.jl")                                   # alcyon.Algebra.Polynomials.SLV
include("Milne/src/Milne.jl")                               # alcyon.Algebra.Polynomials.Milne
include("RootIsolation/src/RootIsolation.jl")               # alcyon.Algebra.Polynomials.RootIsolation
include("RootIsolationBranch/src/RootIsolationBranch.jl")   # alcyon.Algebra.Polynomials.RootIsolationBranch

end # module Polynomials
