module SturmModule
using Polynomials
include("../PolynomialUtility/PolynomialUtility.jl")



"""
    getSturmSequence(polynom::Polynomial)
returns Sturm sequence of polynomial.
# Examples
```julia-repl
julia> getSturmSequence(Polynomial([1, -7//2, 2, -3]))
Any[Polynomial(1//1 - 7//2*x + 2//1*x^2 - 3//1*x^3), Polynomial(-7//2 + 4//1*x - 9//1*x^2), Polynomial(-20//27 + 55//27*x), Polynomial(783//242)]
4-element Vector{Any}:
 Polynomial(1//1 - 7//2*x + 2//1*x^2 - 3//1*x^3)
 Polynomial(-7//2 + 4//1*x - 9//1*x^2)
 Polynomial(-20//27 + 55//27*x)
 Polynomial(783//242)
```
"""
function getSturmSequence(polynom::Polynomial)
    sturmSequence = []
    p1 = polynom
    p2 = derivative(p1)
    push!(sturmSequence, p1)
    while (length(p2) > 1)
        push!(sturmSequence, p2)
        p3 = PolynomialUtility.minusRemainder(p1, p2)
        p1 = p2
        p2 = p3
    end
    push!(sturmSequence, p2)
    return sturmSequence
end
"""
    function checkSturmSequence(sturmSequence::Vector, limits::Vector)
Checks sign changes in Sturm sequence and returns the result as string
# Examples
```julia-repl
julia> getSturmSequence(Polynomial([1, -7//2, 2, -3]))
Any[Polynomial(1//1 - 7//2*x + 2//1*x^2 - 3//1*x^3), Polynomial(-7//2 + 4//1*x - 9//1*x^2), Polynomial(-20//27 + 55//27*x), Polynomial(783//242)]
4-element Vector{Any}:
 Polynomial(1//1 - 7//2*x + 2//1*x^2 - 3//1*x^3)
 Polynomial(-7//2 + 4//1*x - 9//1*x^2)
 Polynomial(-20//27 + 55//27*x)
 Polynomial(783//242)
```
"""
function signCount(sturmSequence, point)
    valueVector = []
    for i = 1:lastindex(sturmSequence)
        push!(valueVector, sturmSequence[i](point))
    end
    sc = PolynomialUtility.signCount(valueVector)
    return sc
end
"""
recursively finds intervals where sign count difference is 1 and appends to inetrvals vector
"""
function bisection(sturmSequence, lower, sc_lower, upper, sc_upper, intervals)
    if (upper - lower > 2)
        mid = round(Int128, (upper + lower) * Float64(0.5))
    else
        mid = Rational{BigInt}(upper + lower) * (1 // 2)
    end
    sc_mid = signCount(sturmSequence, mid)
    if (sc_mid < sc_lower)
        if (sc_mid == sc_lower - 1)
            if (sturmSequence[1](mid) == 0)
                push!(intervals, [mid, mid])
            else
                push!(intervals, [lower, mid])
            end
        else
            bisection(sturmSequence, lower, sc_lower, mid, sc_mid, intervals)
        end
    end
    if (sc_upper < sc_mid)
        if (sc_upper == sc_mid - 1)
            if (sturmSequence[1](upper) == 0)
                push!(intervals, [upper, upper])
            else
                push!(intervals, [mid, upper])
            end
        else
            bisection(sturmSequence, mid, sc_mid, upper, sc_upper, intervals)
        end
    end
end

"""
finds isoaltion intervals using polynomials of Sturm Sequence
"""
function findIntervals(sturmSequence)
    sc_minus_inf = signCount(sturmSequence, -1 // 0)
    sc_zero = signCount(sturmSequence, 0)
    sc_inf = signCount(sturmSequence, 1 // 0)
    intervals = Vector{Vector{Number}}()
    upper = PolynomialUtility.PUB(sturmSequence[1])
    lower = -upper
    if (sc_zero < sc_minus_inf)
        if (sc_zero == sc_minus_inf - 1)
            push!(intervals, [-1 // 0, 0 // 1])
        else
            lower = -PolynomialUtility.PUB(PolynomialUtility.minusPolynomial(sturmSequence[1]))
            while (signCount(sturmSequence, lower) < sc_minus_inf)
                lower = 2 * lower
            end
            bisection(sturmSequence, lower, sc_minus_inf, 0, sc_zero, intervals)
        end
    end
    if (sc_inf < sc_zero)
        if (sc_inf == sc_zero - 1)
            push!(intervals, [0 // 1, 1 // 0])
        else
            upper = PolynomialUtility.PUB(sturmSequence[1])
            while (signCount(sturmSequence, upper) > sc_inf)
                upper = 2 * upper
            end
            bisection(sturmSequence, 0, sc_zero, upper, sc_inf, intervals)
        end
    end
    return intervals
end
"return isolating intervals for polynomial"
function Sturm(polynom::Polynomial)
    sturmSequence = getSturmSequence(polynom)
    intervals = findIntervals(sturmSequence)
    return intervals
end
function SturmOnlySequence(polynom::Polynomial)
    sturmSequence = getSturmSequence(polynom)
end

end