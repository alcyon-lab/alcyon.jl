# Real root isolation with Sturm sequences. Part of alcyon.Algebra.Polynomials.RootIsolation.
# Authors and origin: h sabri, RootIsolation (hsabri75/rootisolation julia/src/Sturm/Sturm.jl,
# this file, moved with git mv; the copy of the alcyon-lab RootIsolation branch was
# byte-identical and is removed): the module SturmModule.
# Consolidation step 2 (2026): SturmModule works on alcyon's UnivariatePolynomial (and on
# Polynomials.jl polynomials, converted); `sturm(p)` gives the intervals in the common format of
# RootIsolation. Reorganization by concept: SturmModule calls the operations of
# alcyon.Algebra.Polynomials directly (-rem, reflection, the root bounds of root_bounds.jl,
# sign_variations) instead of h sabri's PolynomialUtility names, which are now a compatibility
# module (RootIsolationBranch.PolynomialUtility, compat.jl).
# Bugs fixed in consolidation step 2: Sturm made the input square-free first (a repeated root sent the
# bisection into an endless recursion, StackOverflowError), and a root at 0 that is the only
# root in (-inf, 0] is returned as [0, 0] (it was the interval [-inf, 0] with the root on its
# boundary).

"""
    RootIsolation.SturmModule

Sturm sequences and real root isolation by bisection (h sabri): `getSturmSequence`,
`signCount(sequence, point)`, `Sturm(p)` (intervals `[a, b]`, `[r, r]` for an exact root,
`±1//0` for infinite endpoints).
"""
module SturmModule

import Polynomials as PolynomialsJL
using ...Polynomials: UnivariatePolynomial, AbstractAlcyonPolynomial, degree, derivative, evaluate,
    leading_coefficient, divide_exact, univariate, squarefree_part, sign_variations, reflection,
    kioustelidis_bound, _convert_like

const PJPoly = PolynomialsJL.AbstractPolynomial

"""
    getSturmSequence(polynom)
returns Sturm sequence of polynomial (alcyon `UnivariatePolynomial`s, or Polynomials.jl
polynomials for a Polynomials.jl input).
# Examples
```julia-repl
julia> getSturmSequence(Polynomial([1, -7//2, 2, -3]))
4-element Vector{Polynomial{Rational{BigInt}, :x}}:
 Polynomial(1//1 - 7//2*x + 2//1*x^2 - 3//1*x^3)
 Polynomial(-7//2 + 4//1*x - 9//1*x^2)
 Polynomial(-20//27 + 55//27*x)
 Polynomial(783//242)
```
"""
function getSturmSequence(polynom::UnivariatePolynomial)
    sturmSequence = UnivariatePolynomial[]
    p1 = polynom
    p2 = derivative(p1)
    push!(sturmSequence, p1)
    while (degree(p2) > 0)
        push!(sturmSequence, p2)
        p3 = -rem(p1, p2)      # PolynomialUtility.minusRemainder
        p1 = p2
        p2 = p3
    end
    push!(sturmSequence, p2)
    return sturmSequence
end
getSturmSequence(polynom::PJPoly) =
    [_convert_like(q, polynom) for q in getSturmSequence(univariate(polynom))]
getSturmSequence(polynom::AbstractAlcyonPolynomial) = getSturmSequence(univariate(polynom))

# value of a polynomial at a point, ±1//0 meaning ±infinity
_value(p::PJPoly, point) = p(point)
function _value(p::UnivariatePolynomial, point)
    if point isa Rational && iszero(denominator(point))
        iszero(p) && return 0
        s = sign(leading_coefficient(p))
        return point < 0 && isodd(degree(p)) ? -s : s
    end
    return evaluate(p, point)
end

"""
    signCount(sturmSequence, point)
the number of sign changes of the Sturm sequence at `point` (±1//0 for ±infinity)
"""
function signCount(sturmSequence, point)
    valueVector = []
    for i = 1:lastindex(sturmSequence)
        push!(valueVector, _value(sturmSequence[i], point))
    end
    sc = sign_variations(valueVector)     # h sabri's one-argument signCount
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
            if (_value(sturmSequence[1], mid) == 0)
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
            if (_value(sturmSequence[1], upper) == 0)
                push!(intervals, [upper, upper])
            else
                push!(intervals, [mid, upper])
            end
        else
            bisection(sturmSequence, mid, sc_mid, upper, sc_upper, intervals)
        end
    end
end

# h sabri's PUB: the Kioustelidis bound of the positive roots, rounded up (Polynomials,
# root_bounds.jl)
_pub(u::UnivariatePolynomial) = ceil(BigInt, kioustelidis_bound(u))

"""
finds isoaltion intervals using polynomials of Sturm Sequence
"""
function findIntervals(sturmSequence)
    sc_minus_inf = signCount(sturmSequence, -1 // 0)
    sc_zero = signCount(sturmSequence, 0)
    sc_inf = signCount(sturmSequence, 1 // 0)
    intervals = Vector{Vector{Number}}()
    upper = _pub(sturmSequence[1])
    lower = -upper
    if (sc_zero < sc_minus_inf)
        if (sc_zero == sc_minus_inf - 1)
            # fixed in consolidation step 2: the only root in (-inf, 0] may be 0 itself
            if (_value(sturmSequence[1], 0) == 0)
                push!(intervals, [0 // 1, 0 // 1])
            else
                push!(intervals, [-1 // 0, 0 // 1])
            end
        else
            lower = -_pub(reflection(sturmSequence[1]))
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
            upper = _pub(sturmSequence[1])
            while (signCount(sturmSequence, upper) > sc_inf)
                upper = 2 * upper
            end
            bisection(sturmSequence, 0, sc_zero, upper, sc_inf, intervals)
        end
    end
    return intervals
end

# fixed in consolidation step 2: the Sturm sequence of a polynomial with a repeated root ends
# with their gcd, and the bisection never terminated; use the square-free part p / gcd(p, p')
# (Polynomials.squarefree_part since the reorganization by concept; it was the local
# `_squarefree`; a constant is kept as it is)

"return isolating intervals for polynomial"
function Sturm(polynom::UnivariatePolynomial)
    sturmSequence = getSturmSequence(degree(polynom) <= 0 ? polynom : squarefree_part(polynom))
    intervals = findIntervals(sturmSequence)
    return intervals
end
Sturm(polynom::PJPoly) = Sturm(univariate(polynom))
Sturm(polynom::AbstractAlcyonPolynomial) = Sturm(univariate(polynom))
function SturmOnlySequence(polynom)
    sturmSequence = getSturmSequence(polynom)
end

end # module SturmModule

"""
    sturm_sequence(p) -- the Sturm sequence `p, p', -rem(p, p'), ...` of a univariate polynomial
"""
sturm_sequence(p::AbstractAlcyonPolynomial) = SturmModule.getSturmSequence(univariate(p))

"""
    count_real_roots(p[, a, b]) -- the number of distinct real roots of `p` (in `(a, b]`), by
Sturm's theorem (`a`, `b` rational, or `±1//0` for infinity)
"""
function count_real_roots(p::AbstractAlcyonPolynomial, a = -1 // 0, b = 1 // 0)
    u = univariate(p)
    degree(u) <= 0 && return 0
    seq = sturm_sequence(squarefree_part(u))
    return SturmModule.signCount(seq, a) - SturmModule.signCount(seq, b)
end

"""
    sturm(p) -> Vector{Tuple{Rational{BigInt},Rational{BigInt}}}

The real roots of the univariate polynomial `p`, isolated with Sturm sequences (h sabri's
`Sturm`), in the common format of RootIsolation: sorted, disjoint, `(r, r)` for an exact
rational root, the open interval `(a, b)` otherwise (infinite endpoints replaced by a root
bound).
"""
function sturm(p::AbstractAlcyonPolynomial)
    u = UPoly(univariate(p))
    degree(u) <= 0 && return Tuple{QQRat,QQRat}[]
    return _normalize_intervals(SturmModule.Sturm(u), u)
end

# the legacy interval lists of Sturm / Vincent ([a, b], ±1//0) in the common format
function _normalize_intervals(ivs, u::UnivariatePolynomial)
    B = root_bound(u)
    fin(x) = iszero(denominator(x)) ? (x > 0 ? B : -B) : QQRat(x)
    r = Tuple{QQRat,QQRat}[]
    for iv in ivs
        a, b = fin(min(iv...)), fin(max(iv...))
        push!(r, (a, b))
    end
    return sort!(r)
end
