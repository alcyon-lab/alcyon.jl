using Test
include("PolynomialUtility.jl")
include("Sturm.jl")

#minusremainder(polynom::Polynomial, divisor::Polynomial)
@test PolynomialUtility.minusRemainder(Polynomial([1//1, - 7//2, 2//1, - 3//1]),Polynomial([-7//2, 4//1, - 9//1]))==Polynomial([-20//27, 55//27])
@test PolynomialUtility.minusRemainder(Polynomial([-7//2, 4//1, - 9//1]), Polynomial([-20//27, 55//27]))==Polynomial([783//242])

#getSturmSequence(polynom::Polynomial)
@test getSturmSequence(Polynomial([1, -7//2, 2, -3]))==
[Polynomial([1//1, - 7//2, 2//1, - 3//1]),Polynomial([-7//2, 4//1, - 9//1]),Polynomial([-20//27, 55//27]),Polynomial([783//242])]

#function checkSturmSequence(sturmSequence::Vector, limits::Vector)
@test checkSturmSequence(getSturmSequence(Polynomial([1, -7//2, 2, -3])), [-10,-1, 0, 1, 10])==
"1//1 - 7//2*x + 2//1*x^2 - 3//1*x^3\n-7//2 + 4//1*x - 9//1*x^2\n-20//27 + 55//27*x\n783//242\n-10\t+--+ sign change: 2\n-1\t+--+ sign change: 2\n0\t+--+ sign change: 2\n1\t--++ sign change: 1\n10\t--++ sign change: 1\nbetween 0 and 1 there are 1 roots"
@test checkSturmSequence([Polynomial([1//1, - 7//2, 2//1, - 3//1]),Polynomial([-7//2, 4//1, - 9//1]),Polynomial([-20//27, 55//27]),Polynomial([783//242])], [-10,-1, 0, 1, 10])==
"1//1 - 7//2*x + 2//1*x^2 - 3//1*x^3\n-7//2 + 4//1*x - 9//1*x^2\n-20//27 + 55//27*x\n783//242\n-10\t+--+ sign change: 2\n-1\t+--+ sign change: 2\n0\t+--+ sign change: 2\n1\t--++ sign change: 1\n10\t--++ sign change: 1\nbetween 0 and 1 there are 1 roots"
