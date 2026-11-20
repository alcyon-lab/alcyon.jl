# alcyon.Geometry.GFPolyhedraArithmetic: arithmetic of generating functions of polyhedra
# (Betsani, Zafeirakis Zafeirakopoulos), from
# https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic.
# The upstream code is a set of scripts; this file only gathers the library parts into one
# alcyon submodule:
#   * Benchmarks/RatParser.jl : parser/evaluator for LattE `.rat` generating functions
#                               (RatFunction, parse_rat, evaluate, load_rat_blackbox)
#   * Code/Functions.jl       : monomial counting by Hankel determinants / ranks and by
#                               Berlekamp-Massey, sparse interpolation (Ben-Or-Tiwari)
#   * Code/MatrixBOT.jl       : Ben-Or-Tiwari for determinants of polynomial matrices, in
#                               the submodule GFPolyhedraArithmetic.MatrixBOT (it redefines
#                               number_of_monomials_rank / generating_monomials /
#                               generating_coefficients with other meanings)
# Benchmarks/, Applications/, deprecated/, Purgatory/ and Code/G4.jl, Code/becnhmarks/ are
# standalone scripts and are not loaded. Data: data/GFPolyhedraArithmetic/.
module GFPolyhedraArithmetic

include("../Benchmarks/RatParser.jl")
include("../Code/Functions.jl")

module MatrixBOT
include("../Code/MatrixBOT.jl")
end

end # module GFPolyhedraArithmetic
