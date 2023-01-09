using Polynomials
using Test
using Dates



include("../src/AlgebraicNumbers/AlgebraicNumber.jl")

T = Int128
#t=now()

c1 = AlgebraicNumber.ContinuedFraction(T(1))
#println(AlgebraicNumber.to_rational(c1))
c2 = AlgebraicNumber.ContinuedFraction(T(2))

c3 = AlgebraicNumber.ContinuedFraction(T(3))
c0 = c1 - c1
c1p= c3 - c2

@test AlgebraicNumber.to_rational( c1 ) == 1//1
@test AlgebraicNumber.to_rational( AlgebraicNumber.ContinuedFraction(T(7)) - AlgebraicNumber.ContinuedFraction(T(4)) ) == 3//1
@test AlgebraicNumber.to_rational( c2 ) == 2//1
@test AlgebraicNumber.to_rational( c3 ) == 3//1
@test AlgebraicNumber.to_rational( c0 ) == 0//1


cubeRoot2 = AlgebraicNumber.ContinuedFraction(Polynomials.Polynomial{T}([-2,0,0,1]))
cubeRoot3 = AlgebraicNumber.ContinuedFraction(Polynomials.Polynomial{T}([-3,0,0,1]))
cubeRoot6 = AlgebraicNumber.ContinuedFraction(Polynomials.Polynomial{T}([-6,0,0,1]))
zero=cubeRoot2-cubeRoot2

squareRoot2 = AlgebraicNumber.ContinuedFraction(Polynomials.Polynomial{T}([-2,0,1]))
squareRoot3 = AlgebraicNumber.ContinuedFraction(Polynomials.Polynomial{T}([-3,0,1]))
squareRoot6 = AlgebraicNumber.ContinuedFraction(Polynomials.Polynomial{T}([-6,0,1]))

@test AlgebraicNumber.to_rational( squareRoot2 - (squareRoot6/squareRoot3) ) == 0//1
@test AlgebraicNumber.to_rational( cubeRoot2 - cubeRoot2 ) == 0//1
#@test AlgebraicNumber.to_rational( cubeRoot3 - cubeRoot3 ) == 0//1
#@test AlgebraicNumber.to_rational( cubeRoot6 - cubeRoot6 ) == 0//1


@test AlgebraicNumber.to_rational( cubeRoot2 * cubeRoot2 * cubeRoot2 ) == 2//1
@test AlgebraicNumber.to_rational( cubeRoot3 * cubeRoot3 * cubeRoot3 ) == 3//1
#@test AlgebraicNumber.to_rational( cubeRoot6 * cubeRoot6 * cubeRoot6 ) == 6//1

#@test AlgebraicNumber.to_rational( cubeRoot2 / cubeRoot2 ) == 1//1
#@test AlgebraicNumber.to_rational( cubeRoot3 / cubeRoot3 ) == 1//1
@test AlgebraicNumber.to_rational( cubeRoot6 / cubeRoot6 ) == 1//1
#@test AlgebraicNumber.to_rational( cubeRoot2 * cubeRoot3 / cubeRoot6 ) == 1//1

squareRoot2 = AlgebraicNumber.ContinuedFraction(Polynomials.Polynomial{T}([-2,0,1]))
squareRoot3 = AlgebraicNumber.ContinuedFraction(Polynomials.Polynomial{T}([-3,0,1]))
squareRoot3MinusSquareRoot2 = AlgebraicNumber.ContinuedFraction(Polynomials.Polynomial{T}([1,0,-10,0,1]))
#=
res = squareRoot2 * squareRoot2
println(AlgebraicNumber.to_rational(res))
println(res.convergents)
=#

println("Test finished")