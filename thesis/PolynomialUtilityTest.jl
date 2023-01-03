
using Polynomials
using Test

include("PolynomialUtility.jl")

T = Int128

# TODO
# Test cases for minus remainder
# Test cases for divideX
# Test cases for PLB


# signCount
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([3,6,2])) == 0
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([1])) == 0
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([0,-1])) == 0
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([-1,0])) == 0
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([0,1])) == 0
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([1,0])) == 0
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([1,0,1])) == 0
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([-2,0,1])) == 1
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([-2,1])) == 1
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([0,1,-2])) == 1
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([0,1,-2,0])) == 1
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([-1,0,1,-2])) == 2
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([1,0,1,-2,4])) == 2
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([0,-1,-2,2,-1])) == 2
@test PolynomialUtility.signCount(Polynomials.Polynomial{T}([-1,0,1,-2,3])) == 3

# leading
@test PolynomialUtility.leading(Polynomials.Polynomial{T}([0])) == 0
@test PolynomialUtility.leading(Polynomials.Polynomial{T}([8])) == 8
@test PolynomialUtility.leading(Polynomials.Polynomial{T}([-3])) == -3
@test PolynomialUtility.leading(Polynomials.Polynomial{T}([3,5])) == 5
@test PolynomialUtility.leading(Polynomials.Polynomial{T}([3,6,2])) == 2
@test PolynomialUtility.leading(Polynomials.Polynomial{T}([3,6,-2])) == -2
@test PolynomialUtility.leading(Polynomials.Polynomial{T}([3,6,-2,0])) == -2

# synthetic division
@test PolynomialUtility.syntheticDivision(Polynomials.Polynomial{T}([-4,7,2]),3) == (Polynomials.Polynomial{T}([13,2]),35)
@test PolynomialUtility.syntheticDivision(Polynomials.Polynomial{T}([3,2,-5,1]),3) == (Polynomials.Polynomial{T}([-4,-2,1]),-9)
@test PolynomialUtility.syntheticDivision(Polynomials.Polynomial{T}([5,4,-3,2]),-2) == (Polynomials.Polynomial{T}([18,-7,2]),-31)
@test PolynomialUtility.syntheticDivision(Polynomials.Polynomial{T}([3,-1,-5,2]),-3) == (Polynomials.Polynomial{T}([32,-11,2]),-93)
@test PolynomialUtility.syntheticDivision(Polynomials.Polynomial{T}([-8,-6,1,2]),2) == (Polynomials.Polynomial{T}([4,5,2,]),0)
@test PolynomialUtility.syntheticDivision(Polynomials.Polynomial{T}([6,2,1]),1) == (Polynomials.Polynomial{T}([3,1]),9)
@test PolynomialUtility.syntheticDivision(Polynomials.Polynomial{T}([-4,0,-2,1]),3) == (Polynomials.Polynomial{T}([3,1,1]),5)

# transformation
@test PolynomialUtility.transformation(Polynomials.Polynomial{T}([3,2,-5,1]),3) == Polynomials.Polynomial{T}([-9,-1,4,1])
@test PolynomialUtility.transformation(Polynomials.Polynomial{T}([-1,3,1,4]),-3) == Polynomials.Polynomial{T}([-109,105,-35,4])
@test PolynomialUtility.transformation(Polynomials.Polynomial{T}([-3,5,2,4]),2) == Polynomials.Polynomial{T}([47,61,26,4])

# revPolynomial
@test PolynomialUtility.revPolynomial(Polynomials.Polynomial{T}([0])) == Polynomials.Polynomial{T}([0])
@test PolynomialUtility.revPolynomial(Polynomials.Polynomial{T}([5])) == Polynomials.Polynomial{T}([5])
@test PolynomialUtility.revPolynomial(Polynomials.Polynomial{T}([3,0])) == Polynomials.Polynomial{T}([3])
@test PolynomialUtility.revPolynomial(Polynomials.Polynomial{T}([-3,0])) == Polynomials.Polynomial{T}([-3])
@test PolynomialUtility.revPolynomial(Polynomials.Polynomial{T}([3,2,-5,1])) == Polynomials.Polynomial{T}([1,-5,2,3])

# minusPolynomial
@test PolynomialUtility.minusPolynomial(Polynomials.Polynomial{T}([0])) == Polynomials.Polynomial{T}([0])
@test PolynomialUtility.minusPolynomial(Polynomials.Polynomial{T}([1])) == Polynomials.Polynomial{T}([1])
@test PolynomialUtility.minusPolynomial(Polynomials.Polynomial{T}([-3])) == Polynomials.Polynomial{T}([-3])
@test PolynomialUtility.minusPolynomial(Polynomials.Polynomial{T}([0,2])) == Polynomials.Polynomial{T}([0,-2])
@test PolynomialUtility.minusPolynomial(Polynomials.Polynomial{T}([0,-3,4])) == Polynomials.Polynomial{T}([0,3,4])
@test PolynomialUtility.minusPolynomial(Polynomials.Polynomial{T}([1,2,3,4,5])) == Polynomials.Polynomial{T}([1,-2,3,-4,5])

# PUB
@test PolynomialUtility.PUB(Polynomials.Polynomial{T}([1])) == 2
@test PolynomialUtility.PUB(Polynomials.Polynomial{T}([1,0,-2,6,3])) == 3
@test PolynomialUtility.PUB(Polynomials.Polynomial{T}([-9,0,-2,-6,3])) == 4
@test PolynomialUtility.PUB(Polynomials.Polynomial{T}([-3,-6,-1,4,2])) == 4
@test PolynomialUtility.PUB(Polynomials.Polynomial{T}([-32,-40,-12,2,1])) == 41
@test PolynomialUtility.PUB(Polynomials.Polynomial{T}([12,-4,-9,0,1])) == 13