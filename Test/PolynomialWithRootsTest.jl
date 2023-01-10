using Test
using Polynomials

include("../src/DataSet/PolynomialWithRoots.jl")

#getPolynomialwithARoot
@test coeffs(PolynomialWithRoots.getPolynomialwithARoot([3//1, 1//2]))==[-3//1, 0//1, 1//1]
@test coeffs(PolynomialWithRoots.getPolynomialwithARoot([3//1, 1//1]))==[-3//1, 1//1]
@test coeffs(PolynomialWithRoots.getPolynomialwithARoot([3//7, 1//1]))==[-3//7, 1//1]
@test coeffs(PolynomialWithRoots.getPolynomialwithARoot([-3//7, 1//1]))==[3//7, 1//1]
@test coeffs(PolynomialWithRoots.getPolynomialwithARoot([11//23, 1//3]))==[-11//23, 0//1, 0//1, 1//1]
@test coeffs(PolynomialWithRoots.getPolynomialwithARoot([-5//1, 1//4]))==[5//1, 0//1, 0//1, 0//1, 1//1]

#getPolynomialwithRoots
@test coeffs(PolynomialWithRoots.getPolynomialwithRoots( Set([[-5//1, 1//1],[5//1, 1//1]]) ))==[-25//1, 0//1, 1//1]
@test coeffs(PolynomialWithRoots.getPolynomialwithRoots( Set([[2//1, 1//1], [2//1, 1//1]])))==[ -2//1, 1//1]  #Single root
@test coeffs(PolynomialWithRoots.getPolynomialwithRoots( Set([[2//1, 1//1], [2//1, 1//1], [2//1, 1//1]])))==[ -2//1, 1//1]  #Single root
@test coeffs(PolynomialWithRoots.getPolynomialwithRoots( Set([[9//5, 1//3], [2//1, 1//2], [2//1, 1//2], [2//1, 1//2], [9//5, 1//3]])))==[18//5, 0//1, -9//5, -2//1, 0//1, 1//1] #Single root
@test coeffs(PolynomialWithRoots.getPolynomialwithRoots( Set([[4//1, 1//2] ])))==[ -4//1, 0//1, 1//1]  
@test coeffs(PolynomialWithRoots.getPolynomialwithRoots( Set([[2//1, 1//1], [-2//1, 1//1]])))==[ -4//1, 0//1, 1//1] 
@test coeffs(PolynomialWithRoots.getPolynomialwithRoots( Set([[4//1, 1//2], [2//1, 1//1], [-2//1, 1//1]]))) != [ -4//1, 0//1, 1//1]  #Not Single root
@test coeffs(PolynomialWithRoots.getPolynomialwithRoots( Set([[9//5, 1//3], [2//1, 1//2]])))==[18//5, 0//1, -9//5, -2//1, 0//1, 1//1]
@test coeffs(PolynomialWithRoots.getPolynomialwithRoots( Set([[9//1,1//2], [6//7,1//3]])))==[54//7, 0//1, -6//7, -9//1, 0//1, 1//1]
@test coeffs(PolynomialWithRoots.getPolynomialwithRoots( Set([[3//1,1//1], [2//1,1//1], [2//3,1//3]   ])))==[ -4//1, 10//3, -2//3, 6//1, -5//1, 1//1]

# getTestPolynomial(str:: AbstractString)
tpFromString = PolynomialWithRoots.getTestPolynomial("{25//8, -25//8, -35//4, 65//8, 45//8, -13//4, -7//4, -1//1, 1//1
(1//1)^(1//1), (1//2)^(1//2), (5//4)^(1//2), (5//1)^(1//3)}")
@test coeffs(tpFromString.polynom) == [25//8, -25//8, -35//4, 65//8, 45//8, -13//4, -7//4, -1//1, 1//1]
@test tpFromString.roots ==  Set([ [1//1, 1//1], [1//2, 1//2], [5//4, 1//2], [5//1, 1//3]  ])
@test tpFromString.sRoots ==  "(1//1)^(1//1), (1//2)^(1//2), (5//4)^(1//2), (5//1)^(1//3)"


# getTestPolynomial(polynom:: Polynomial,roots:: Set{Vector{Number}})
tpFromPolynomAndRoots = PolynomialWithRoots.getTestPolynomial( tpFromString.polynom, tpFromString.roots )
@test coeffs(tpFromPolynomAndRoots.polynom) == [25//8, -25//8, -35//4, 65//8, 45//8, -13//4, -7//4, -1//1, 1//1]
@test tpFromPolynomAndRoots.roots ==  Set([ [1//1, 1//1], [1//2, 1//2], [5//4, 1//2], [5//1, 1//3]  ])
@test tpFromPolynomAndRoots.sRoots ==  "(1//1)^(1//1), (1//2)^(1//2), (5//4)^(1//2), (5//1)^(1//3)"

# generateRoots(degree::Int, radicandLimit:: Int, indexlimit::Int)
#@test (PolynomialWithRoots.generateRoots(1,1,1,1) == Set([[ 1//1, 1//1]]) ||  PolynomialWithRoots.generateRoots(1,1,1,1) == Set([[ -1//1, 1//1]]))


