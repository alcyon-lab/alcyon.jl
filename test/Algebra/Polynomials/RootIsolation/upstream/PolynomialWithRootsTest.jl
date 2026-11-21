# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation),
# julia/Test/PolynomialWithRootsTest.jl (run by ../runtests.jl).
using Test
using Polynomials

include("../../../../../data/rootisolation/generators/PolynomialWithRoots.jl")# ../DataSet/PolynomialWithRoots.jl")

#getPolynomialwithARoot
@test PolynomialWithRoots.getPolynomialwithARoot([3 // 1, 2]) == Polynomial([-3 // 1, 0, 1])

@test PolynomialWithRoots.getPolynomialwithARoot([3 // 1, 1]) == Polynomial([-3 // 1, 1 // 1])
@test PolynomialWithRoots.getPolynomialwithARoot([3 // 7, 1]) == Polynomial([-3 // 7, 1 // 1])
@test PolynomialWithRoots.getPolynomialwithARoot([-3 // 7, 1]) == Polynomial([3 // 7, 1 // 1])
@test PolynomialWithRoots.getPolynomialwithARoot([11 // 23, 3]) == Polynomial([-11 // 23, 0 // 1, 0 // 1, 1 // 1])
@test PolynomialWithRoots.getPolynomialwithARoot([-5 // 1, 4]) == Polynomial([5, 0, 0, 0, 1])

#getPolynomialwithRoots
@test PolynomialWithRoots.getPolynomialCoefficients(Set([[-5 // 1, 1], [5 // 1, 1]])) == [-25 // 1, 0 // 1, 1 // 1]
@test PolynomialWithRoots.getPolynomialCoefficients(Set([[2 // 1, 1], [2 // 1, 1]])) == [-2 // 1, 1 // 1]  #Single root
@test PolynomialWithRoots.getPolynomialCoefficients(Set([[2 // 1, 1], [2 // 1, 1], [2 // 1, 1]])) == [-2 // 1, 1 // 1] #Single root
@test PolynomialWithRoots.getPolynomialCoefficients(Set([[9 // 5, 3], [2 // 1, 2], [2 // 1, 2], [2 // 1, 2], [9 // 5, 3]])) == [18 // 5, 0 // 1, -9 // 5, -2 // 1, 0 // 1, 1 // 1] #Single root
@test PolynomialWithRoots.getPolynomialCoefficients(Set([[4 // 1, 2]])) == [-4 // 1, 0 // 1, 1 // 1]
@test PolynomialWithRoots.getPolynomialCoefficients(Set([[2 // 1, 1], [-2 // 1, 1]])) == [-4 // 1, 0 // 1, 1 // 1]
@test PolynomialWithRoots.getPolynomialCoefficients(Set([[4 // 1, 2], [2 // 1, 1], [-2 // 1, 1 // 1]])) != [-4 // 1, 0 // 1, 1 // 1]  #Not Single root
@test PolynomialWithRoots.getPolynomialCoefficients(Set([[9 // 5, 3], [2 // 1, 2]])) == [18 // 5, 0 // 1, -9 // 5, -2 // 1, 0 // 1, 1 // 1]
@test PolynomialWithRoots.getPolynomialCoefficients(Set([[9 // 1, 2], [6 // 7, 3]])) == [54 // 7, 0 // 1, -6 // 7, -9 // 1, 0 // 1, 1 // 1]
@test PolynomialWithRoots.getPolynomialCoefficients(Set([[3 // 1, 1], [2 // 1, 1 // 1], [2 // 3, 3]])) == [-4 // 1, 10 // 3, -2 // 3, 6 // 1, -5 // 1, 1 // 1]

