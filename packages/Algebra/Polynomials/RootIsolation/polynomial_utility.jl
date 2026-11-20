# PolynomialUtility: the polynomial helpers of h sabri's real root isolation code.
# Part of alcyon.Algebra.Polynomials.RootIsolation (module RootIsolation.PolynomialUtility).
# Authors and origin: h sabri, RootIsolation (hsabri75/rootisolation julia/src/PolynomialUtility/
# PolynomialUtility.jl, this file, moved with git mv; the copy of the alcyon-lab RootIsolation
# branch was byte-identical and is removed).
# Consolidation step 2 (2026): every function works on the polynomials of alcyon
# (UnivariatePolynomial) and, as before, on Polynomials.jl polynomials (converted to alcyon's and
# back, the result is a Polynomials.Polynomial{Rational{BigInt}}). The polynomial arithmetic
# (gcd, divide, square-free part, transformations) is that of alcyon.Algebra.Polynomials; the
# own gcd / lcm / divide, which shadowed Base.gcd and no longer worked with the current
# Polynomials.jl, are replaced. The number helpers (gcdNumber, lcm of numbers, bit sizes,
# toIntegerCoefficients, signCount) moved to alcyon.Arithmetic (numbers.jl) and are re-exported
# here. signCountOld (it called an undefined signCountVector) is dropped.

"""
    RootIsolation.PolynomialUtility

The polynomial helpers of h sabri's root isolation code (sign counts, synthetic division,
Taylor shifts, root bounds of Kioustelidis and Cauchy, ...), on alcyon's
`UnivariatePolynomial` and on Polynomials.jl polynomials.
"""
module PolynomialUtility

import Polynomials as PolynomialsJL
using ...Polynomials: UnivariatePolynomial, AbstractAlcyonPolynomial, QQRat, coefficients, degree,
    leading_coefficient, derivative, divide_exact, taylor_shift, reversal, reflection,
    is_squarefree, var, to_polynomials_jl, univariate, squarefree_part
import ...Polynomials
import .....Arithmetic
using .....Arithmetic: signCount, gcdNumber, lcmNumber, toIntegerCoefficients,
    getBitSizeOfCoefficient, getBitSizeOfVector, serializeVector

const PJPoly = PolynomialsJL.AbstractPolynomial
const AnyPoly = Union{UnivariatePolynomial,PJPoly}

# Polynomials.jl <-> alcyon (the variable is kept)
_u(p::UnivariatePolynomial) = p
_u(p::AbstractAlcyonPolynomial) = univariate(p)
_u(p::PJPoly) = UnivariatePolynomial(collect(PolynomialsJL.coeffs(p)), Symbol(PolynomialsJL.indeterminate(p)))
_back(u::UnivariatePolynomial, ::UnivariatePolynomial) = u
_back(u::UnivariatePolynomial, ::AbstractAlcyonPolynomial) = u
_back(u::UnivariatePolynomial, ::PJPoly) = to_polynomials_jl(u)
_coeffs(p::UnivariatePolynomial) = coefficients(p)
_coeffs(p::PJPoly) = PolynomialsJL.coeffs(p)

"""lcm of numbers (alcyon.Arithmetic.lcmNumber; the name of PolynomialUtility)"""
const lcm = lcmNumber

"""
Gives the leading coefficient of polynomial
"""
leading(polynom::PJPoly) = polynom[lastindex(polynom)]
leading(polynom::UnivariatePolynomial) = iszero(polynom) ? zero(QQRat) : leading_coefficient(polynom)

"""
Divides polynomial to (x-a) and gives the quotient and the remainder
"""
function syntheticDivision(polynom::AnyPoly, a)
  u = _u(polynom)
  x = UnivariatePolynomial([0, 1], var(u))
  q, r = divrem(u, x - a)
  return _back(q, polynom), QQRat(Polynomials.constant_value(r))
end

"""
Divides polynomial to divisor and return minus of remainder polynomial
"""
minusRemainder(polynom::AnyPoly, divisor::AnyPoly) = _back(-rem(_u(polynom), _u(divisor)), polynom)

"""
Checks whether polynomial is squarefree
"""
isSquareFree(polynom::AnyPoly) = is_squarefree(_u(polynom))

"""
Square-free part p / gcd(p, p') (the name is the original one; it is not a factorization):
h sabri's name of `Polynomials.squarefree_part` (monic result)
"""
squareFreeFactorization(polynom::AnyPoly) = _back(squarefree_part(_u(polynom)), polynom)

"""
Converts to monic polynomial
"""
toMonic(polynom::AnyPoly) = (u = _u(polynom); _back(u / leading_coefficient(u), polynom))

"""
Returns the (monic) gcd of two input polynomials
"""
gcd(polynom1::AnyPoly, polynom2::AnyPoly) = _back(Base.gcd(_u(polynom1), _u(polynom2)), polynom1)

"""
Long division: (quotient, remainder), or nothing if the divisor has a larger degree
"""
function divide(dividend::AnyPoly, divisor::AnyPoly)
  u, w = _u(dividend), _u(divisor)
  degree(u) < degree(w) && return nothing
  q, r = divrem(u, w)
  return _back(q, dividend), _back(r, dividend)
end

"""
Divides polynomial by X assuming constant coefficient is zero
"""
divideX(polynom::AnyPoly) = (u = _u(polynom); _back(UnivariatePolynomial(coefficients(u)[2:end], var(u)), polynom))

"""
Calculates p(x+a)
"""
transformation(polynom::AnyPoly, a) = _back(taylor_shift(_u(polynom), a), polynom)
"""
Calculates p(1/x)
"""
revPolynomial(polynom::AnyPoly) = _back(reversal(_u(polynom)), polynom)
"""
Calculates p(1/(x+a))
"""
revTransformation(polynom::AnyPoly, a) = transformation(revPolynomial(polynom), a)
"""
Calculates p(-x)
"""
minusPolynomial(polynom::AnyPoly) = _back(reflection(_u(polynom)), polynom)

"""
Calculates lower bound (reciprocal of reverse polynomial upper bound)
"""
@inline function Kioustelidis_Float(poly::AnyPoly)
  polynom = PolynomialUtility.toMonic(poly)
  maxValue = BigFloat(0)
  n = length(_coeffs(polynom)) - 1
  for k = 1:n
    fnk = _coeffs(polynom)[(n-k)+1]
    if (fnk < 0)
      vv = (abs(BigFloat(fnk)))^(1 / k)
      (maxValue < vv) && (maxValue = vv)
    end
  end
  retval = BigFloat(2 * maxValue)
  return retval
end

@inline function PLB(polynom::AnyPoly)
  revPoly = revPolynomial(polynom)
  revUpperBound = Kioustelidis_Float(revPoly)
  if (revUpperBound == 0)
    revUpperBound = cauchyII_Float(revPoly)
  end
  return floor(BigInt, 1 / revUpperBound)
end

@inline function PUB(polynom::AnyPoly)
  return ceil(BigInt, Kioustelidis_Float(polynom))
end

@inline function cauchyII_Float(polynom::AnyPoly)
  maxValue = BigFloat(0)
  cs = _coeffs(polynom)
  n = length(cs) - 1
  fn = cs[end]
  if (denominator(fn) == 1)
    fn = numerator(fn)
  end
  for j = 0:n-1
    fj = cs[j+1]
    if (denominator(fj) == 1)
      fj = numerator(fj)
    end
    vv = (n * abs((fj) / fn))^(1 / (n - j))
    (maxValue < vv) && (maxValue = vv)
  end
  return BigFloat(maxValue)
end

function cauchyI_Float(polynom::AnyPoly)
  maxValue = 0
  cs = _coeffs(polynom)
  n = length(cs) - 1
  fn = cs[n+1]
  for j = 0:(n-1)
    fj = cs[j+1]
    vv = abs(fj / fn)
    (maxValue < vv) && (maxValue = vv)
  end
  return BigFloat(1 + maxValue)
end

end # module PolynomialUtility
