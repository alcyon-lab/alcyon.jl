
using Polynomials
using Test

include("../src/PolynomialUtility/PolynomialUtility.jl")

T = Int128

# TODO
# Test cases for minus remainder
# Test cases for divideX
# Test cases for PLB


# signCount
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([3,6,2]))) == 0
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([1]))) == 0
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([0,-1]))) == 0
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([-1,0]))) == 0
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([0,1]))) == 0
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([1,0]))) == 0
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([1,0,1]))) == 0
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([-2,0,1]))) == 1
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([-2,1]))) == 1
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([0,1,-2]))) == 1
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([0,1,-2,0]))) == 1
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([-1,0,1,-2]))) == 2
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([1,0,1,-2,4]))) == 2
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([0,-1,-2,2,-1]))) == 2
@test PolynomialUtility.signCount(coeffs( Polynomials.Polynomial{T}([-1,0,1,-2,3]))) == 3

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

# @test PolynomialUtility.PUB(Polynomials.Polynomial{T}([1])) == 2
# @test PolynomialUtility.PUB(Polynomials.Polynomial{T}([1,0,-2,6,3])) == 3
# @test PolynomialUtility.PUB(Polynomials.Polynomial{T}([-9,0,-2,-6,3])) == 4
# @test PolynomialUtility.PUB(Polynomials.Polynomial{T}([-3,-6,-1,4,2])) == 4
# @test PolynomialUtility.PUB(Polynomials.Polynomial{T}([-32,-40,-12,2,1])) == 41
# @test PolynomialUtility.PUB(Polynomials.Polynomial{T}([12,-4,-9,0,1])) == 13
@test PolynomialUtility.cauchyI(Polynomials.Polynomial{T}([97995998, -3959960, 59800, -400, 1])) == 97995999
@test PolynomialUtility.cauchyII(Polynomials.Polynomial{T}([97995998, -3959960, 59800, -400, 1])) == 1600
@test PolynomialUtility.Kioustelidis(Polynomials.Polynomial{T}([97995998, -3959960, 59800, -400, 1])) == 800
@test PolynomialUtility.PUB(Polynomials.Polynomial{T}([97995998, -3959960, 59800, -400, 1])) == 800

@test PolynomialUtility.cauchyI(Polynomials.Polynomial{T}([-2,40,-200,0,1])) == 201
@test PolynomialUtility.cauchyII(Polynomials.Polynomial{T}([-2,40,-200,0,1])) == 29
@test PolynomialUtility.Kioustelidis(Polynomials.Polynomial{T}([-2,40,-200,0,1])) == 29
@test PolynomialUtility.PUB(Polynomials.Polynomial{T}([-2,40,-200,0,1])) == 29
#divide

@test PolynomialUtility.divide(Polynomials.Polynomial{T}([1,2]),Polynomials.Polynomial{T}([1,2])) == (Polynomial([1//1]), Polynomial( [0//1]))
@test PolynomialUtility.divide(Polynomials.Polynomial{T}([3,8,2,-6,-10]),Polynomials.Polynomial{T}([2,2,2])) == (Polynomial([4,2,-5]), Polynomial( [-5//1, -4//1]))
@test PolynomialUtility.divide(Polynomials.Polynomial{T}([-10,1,-5,2]),Polynomials.Polynomial{T}([1,-4,1])) == (Polynomial([3,2]), Polynomial( [-13, 11]))
@test PolynomialUtility.divide(Polynomials.Polynomial{T}([-42, 0, -12, 1]),Polynomials.Polynomial{T}([1,-2,1])) == (Polynomial([-10,1]), Polynomial( [-32, -21]))
@test PolynomialUtility.divide(Polynomials.Polynomial{T}([5,35,15]),Polynomials.Polynomial([-44//9, 68//9])) == (Polynomial([1710//289,135//68]), Polynomial( [9805//289]))
@test PolynomialUtility.divide(Polynomials.Polynomial{T}([5,7,0,3]),Polynomials.Polynomial{}([-4//7, 13//5, 1])) == (Polynomial([-39//5,3]), Polynomial( [19//35, 5074//175]))
@test PolynomialUtility.divide(Polynomials.Polynomial{T}([1,2,3]),Polynomials.Polynomial{}([1,2,3])) == (Polynomial([1//1]), Polynomial( [0//1]))
@test PolynomialUtility.divide(Polynomials.Polynomial{}([1//7,3]),Polynomials.Polynomial{}([1//7,3])) == (Polynomial([1//1]), Polynomial( [0//1]))

include("../src/DataSet/PolynomialWithRoots.jl")

# (DataSet.getPolynomialwithRoots)
p1= PolynomialWithRoots.getPolynomialwithARoot([13//2,1])
p2= PolynomialWithRoots.getPolynomialwithARoot([2//7,1])
p3= PolynomialWithRoots.getPolynomialwithARoot([8//5,1])
p4= PolynomialWithRoots.getPolynomialwithARoot([23//11,1])

#PolynomialUtility.gcd   
@test PolynomialUtility.toMonic( PolynomialUtility.gcd(p1*p2*p3, p3))== p3
@test PolynomialUtility.toMonic( PolynomialUtility.gcd(p1*p2*p3, p3*p2))== p3*p2
@test PolynomialUtility.toMonic( PolynomialUtility.gcd(p1*p2*p3, p3*p2*p1))== p3*p2*p1
@test PolynomialUtility.toMonic( PolynomialUtility.gcd(p1*p2*p3, p3*p4))== p3
@test PolynomialUtility.toMonic( PolynomialUtility.gcd(p1*p2*p3, p3*p2*p4))== p3*p2
@test PolynomialUtility.toMonic( PolynomialUtility.gcd(p1*p2*p3, p3*p2*p1*p4))== p3*p2*p1


#squareFreeFactorization
@test PolynomialUtility.toMonic( PolynomialUtility.squareFreeFactorization(p1))== p1
@test PolynomialUtility.toMonic( PolynomialUtility.squareFreeFactorization(p1*p2*p3*p1))== p1*p2*p3
@test PolynomialUtility.toMonic( PolynomialUtility.squareFreeFactorization(p1*p2*p3*p1*p2))== p1*p2*p3
@test PolynomialUtility.toMonic( PolynomialUtility.squareFreeFactorization(p1*p1*p1*p1))== p1
@test PolynomialUtility.toMonic( PolynomialUtility.squareFreeFactorization(p1*p2*p1*p2))== p1*p2

#isSquareFree
@test  PolynomialUtility.isSquareFree(p1)== true
@test  PolynomialUtility.isSquareFree(p1*p2)== true
@test  PolynomialUtility.isSquareFree(p1*p2*p3)== true
@test  PolynomialUtility.isSquareFree(p1*p4)== true
@test  PolynomialUtility.isSquareFree(p1*p1)== false
@test  PolynomialUtility.isSquareFree(p1*p2*p2)== false
@test  PolynomialUtility.isSquareFree(p1*p1*p2*p2)== false
#test PolynomialUtility.isSquareFree(Polynomial([BigInt(-2),72,-648,3,4,5,6,7,8,9,0,1,2,3,4,5,6,7,8,9,0])) ==false
#@test PolynomialUtility.isSquareFree(Polynomial([BigInt(-2),44,-242,0,0,0,0,0,0,0,0,0,0,0,0,1])) ==false
#@test PolynomialUtility.isSquareFree(Polynomial([BigInt(-2),72,-648,0,0,0,0,0,0,0,0,0,1])) ==false
