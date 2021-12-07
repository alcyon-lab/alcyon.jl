using Test
include("CF.jl")

#signCount(polynom::Polynomial)
@test signCount(Polynomial([7,-7,0,1]))==2
@test signCount(Polynomial([5,0]))==0
@test signCount(Polynomial([1,-2,0,-1]))==1
@test signCount(Polynomial([1,0,-2,3]))==2
@test signCount(Polynomial([-1,2,0,2,-2,3,0]))==3

#leading(polynom::Polynomial)
@test leading(Polynomial([7,-7,0,1]))==1
@test leading(Polynomial([5,0]))==5
@test leading(Polynomial([5,1]))==1
@test leading(Polynomial([5,1,0,-6]))==-6

#syntheticDivision(polynom::Polynomial,a)
@test syntheticDivision(Polynomial([7,-7,0,1]),1)==(Polynomial([-6,1,1]), 1)
@test syntheticDivision(Polynomial([-6,1,1]),1)==(Polynomial([2,1]), -4)
@test syntheticDivision(Polynomial([2,1]),1)==(Polynomial([1]), 3)
@test syntheticDivision(Polynomial([24,-24,12,-4,1]),1)==(Polynomial([-15,9,-3,1]), 9)
@test syntheticDivision(Polynomial([-15,9,-3,1]),1)==(Polynomial([7,-2,1]), -8)
@test syntheticDivision(Polynomial([1,0,-2,0,-3,4,-5,6]),1)==(Polynomial([0,0,2,2,5,1,6]), 1)

#transformation(polynom::Polynomial,a::Integer)
@test transformation(Polynomial([7, -7, 0, 1]),1)==Polynomial([1,-4,3,1])
@test transformation(Polynomial([1, -4, 3, 1]),1)==Polynomial([1,5,6,1])
@test transformation(Polynomial([1,-2, -1, 1]),1)==Polynomial([-1,-1,2,1])
@test transformation(Polynomial([24, -24, 12,-4,1]),1)==Polynomial([9,-8,6,0,1])

#revPolynomial(polynom::Polynomial)
@test revPolynomial(Polynomial([7,-7, 0,1]))==Polynomial([1,0,-7,7])
@test revPolynomial(revPolynomial(Polynomial([7,-7, 0,1])))==Polynomial([7,-7, 0,1])

#revTransformation(polynom::Polynomial,a)
@test revTransformation(Polynomial([7,-7, 0,1]),1)==Polynomial([1,7,14,7])
@test revTransformation(Polynomial([1,-4, 3,1]),1)==Polynomial([1,-2,-1,1])
@test revTransformation(Polynomial([1,-2,-1, 1]),1)==Polynomial([-1,-2,1,1])
@test revTransformation(Polynomial([1,0,-2,0,-3,4,-5,6]),1)==Polynomial([1,-9,-4,12,25,19,7,1])
@test revTransformation(Polynomial([1,-9,-4,12,25,19,7,1]),1)==Polynomial([52,101,12,-112,-108,-37,-2,1])

#minusPolynomial(polynom::Polynomial)
@test minusPolynomial(Polynomial([7,-7, 0,1]))==Polynomial([7,7,0,-1])
@test minusPolynomial(Polynomial([7]))==Polynomial([7])
@test minusPolynomial(Polynomial([0,1]))==Polynomial([0,-1])
@test minusPolynomial(Polynomial([0,1,2,3,4,5]))==Polynomial([0,-1,2,-3,4,-5])

#getFraction(contFraction::Vector)
@test getFractionLimits([1])==(1//1, 1//0)
@test getFractionLimits([5])==(5//1, 1//0)
@test getFractionLimits([5,1])==(5//1, 6//1)
@test getFractionLimits([1,2,1])==(3//2, 4//3)

#divideX(polynom::Polynomial)
@test divideX(Polynomial([0,1,2]))==Polynomial([1,2])
@test divideX(Polynomial([1,1,2]))==Polynomial([1,2])
@test divideX(Polynomial([7,-7, 0,1]))==Polynomial([-7,0,1])

#isolatePositive(polynom::Polynomial)
@test isolatePositive(Polynomial([7,-7, 0,1]))==[[1//1, 3//2], [3//2, 2//1]]
@test isolatePositive(minusPolynomial(Polynomial([7,-7, 0,1])))==[[0//1, 1//0]]
@test isolatePositive(Polynomial([24,-24,12,-4,1]))==[]
@test isolatePositive(fromroots(Polynomial, [1,2,4,6]))==[[1//1, 1//1], [2//1, 2//1], [4//1, 4//1], [4//1, 1//0]]
@test isolatePositive(minusPolynomial(fromroots(Polynomial, [1,2,4,6])))==[]

#IsolateByCF(polynom::Polynomial)
@test IsolateByCF(Polynomial([7,-7, 0,1]))==[[-1//0, 0//1], [1//1, 3//2], [3//2, 2//1]]
@test IsolateByCF(Polynomial([1,-1,1,-1,-1,1,1]))==[]
@test IsolateByCF(Polynomial([1,0,-2,0,-3,4,-5,6]))==[[-1//0, 0//1], [1//2, 2//3], [2//3, 1//1]]
