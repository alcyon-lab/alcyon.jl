# Solid partitions on a cube: the number of monomials (and the monomials) of the generating
# function, by sparse interpolation of the black box `blackboxval` (CubeNumberOfMono.jl) at the
# powers of the first 8 primes. GFPolyhedraArithmetic's application (Betsani, Zafeirakis
# Zafeirakopoulos); not loaded by alcyon. Run from this folder:
#   test/jl.sh --project=<repository root> SolidPartCube.jl
# Reorganization by concept: the script used the copies number_of_monomials_faster (in
# CubeNumberOfMono.jl), exponents_of_poly (ExponentsOfPoly.jl, removed) and a
# CoefficientsOfPoly.jl that was not in this folder (Purgatory/; in the history); it now calls the
# library functions of alcyon.Algebra.Polynomials (sparse_interpolation.jl).
using alcyon
using alcyon.Algebra.Polynomials: number_of_monomials_rank, generating_monomials, generating_coefficients
include("CubeNumberOfMono.jl")

# Hankel-rank count from t = 2 (doubling), points (p_1^i, ..., p_8^i); returns (t, values, V, A)
t, Values, _, A = number_of_monomials_rank(pt -> blackboxval(pt), 8, 2, 1)
println(t)
# the monomials (exponents, the roots of the minimal polynomial factored over A) and the
# coefficients (transposed Vandermonde system)
Exponents, _, mis = generating_monomials(Values, _ -> 1, A)
coeffs = generating_coefficients(mis, Values)
