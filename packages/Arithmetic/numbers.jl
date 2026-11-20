# Integer and rational number helpers. Part of alcyon.Arithmetic.
# From h sabri, RootIsolation (julia/src/PolynomialUtility/PolynomialUtility.jl), moved here in
# consolidation step 2 (2026). PolynomialUtility's `lcm(a, b)` / `lcm(v)` shadowed Base.lcm
# inside that module; here they are `lcmNumber`.

"""
    gcdNumber(a, b)

Greatest common divisor of two positive integers by Euclid's algorithm.
From RootIsolation (h sabri), PolynomialUtility.gcdNumber.
"""
function gcdNumber(num1, num2)
    while (true)
        division = div(num1, num2)
        rem = num1 - num2 * division
        if (rem <= 0)
            return num2
        end
        num1 = num2
        num2 = rem
    end
end

"""
    lcmNumber(a, b), lcmNumber(v)

Least common multiple of two positive integers / of a vector of them (1 for an empty
vector). From RootIsolation (h sabri), PolynomialUtility.lcm.
"""
lcmNumber(num1, num2) = div(num1, gcdNumber(num1, num2)) * num2
function lcmNumber(vec)
    if (length(vec) == 0)
        return 1
    end
    lcmi = vec[1]
    for i = 2:lastindex(vec)
        lcmi = lcmNumber(lcmi, vec[i])
    end
    return lcmi
end

"""
    toIntegerCoefficients(cfs) -- the rationals `cfs` times the lcm of their denominators, as BigInts.
From RootIsolation (h sabri), PolynomialUtility.
"""
function toIntegerCoefficients(cfs)
    lcmi = lcmNumber(map(r -> typeof(r) <: Rational ? denominator(r) : 1, cfs))
    return map(r -> BigInt(r * lcmi), cfs)
end

"""
    getBitSizeOfCoefficient(q) -- floor(log2 |num|) + floor(log2 |den|) (0 for 0).
From RootIsolation (h sabri), PolynomialUtility.
"""
function getBitSizeOfCoefficient(num)
    (num == 0) && return 0
    r = Rational(num // 1)
    return floor(Int, log2(abs(numerator(r)))) + floor(Int, log2(abs(denominator(r))))
end

"""    getBitSizeOfVector(cs) -- the largest bit size of the numbers `cs`. From RootIsolation (h sabri)."""
function getBitSizeOfVector(cs)
    maxSize = getBitSizeOfCoefficient(cs[1])
    for i = 2:lastindex(cs)
        bsi = getBitSizeOfCoefficient(cs[i])
        bsi > maxSize && (maxSize = bsi)
    end
    return maxSize
end

# serializeVector (a coefficient vector as a string) and signCount (h sabri's name for
# Polynomials.sign_variations) were here from consolidation step 2 until the reorganization by
# concept: they are not number helpers. Both are in RootIsolation.PolynomialUtility again (h
# sabri's API, packages/Algebra/Polynomials/compat.jl). Deprecated aliases (not exported):
# Arithmetic.signCount below, Arithmetic.serializeVector bound by Polynomials/compat.jl.

# deprecated alias of Polynomials.sign_variations (formerly alcyon.Arithmetic.signCount)
const signCount = sign_variations
