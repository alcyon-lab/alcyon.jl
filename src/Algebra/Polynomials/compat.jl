# The former module paths of the polynomial subpackages, as aliases (deprecated). Part of
# alcyon.Algebra.Polynomials, loaded with RootIsolation (second loading stage).
# Written in consolidation step 2 (2026): the code of these modules now lives in
# alcyon.Algebra.Polynomials (polynomials), alcyon.Algebra.Polynomials.RootIsolation (root
# isolation) and alcyon.Arithmetic (algebraic numbers, intervals, continued fractions); these
# modules only re-export it, so that existing code keeps working (RootIsolationBranch also
# defines PolynomialUtility, h sabri's names as thin wrappers, since the reorganization by
# concept; it is bound as RootIsolation.PolynomialUtility at the end of this file):
#   alcyon.Algebra.Polynomials.SLV                  the SLV port (original author not recorded)
#   alcyon.Algebra.Polynomials.Milne                the Milne port (Zafeirakis Zafeirakopoulos)
#   alcyon.Algebra.Polynomials.RootIsolationBranch  h sabri's code from the alcyon-lab
#                                                   RootIsolation branch

"""
    alcyon.Algebra.Polynomials.SLV

Deprecated alias of the SLV port (real algebraic numbers and real solving). Its names are
re-exported from `alcyon.Algebra.Polynomials` (polynomials, `PRS`),
`alcyon.Algebra.Polynomials.RootIsolation` (`solve_1`, `solve_2`, `solve_h_2`) and
`alcyon.Arithmetic` (`RootOf`, `compare`, `sign_at_1`, `sign_at_2`, `Interval`, ...).
`SLV.QQ` (= `Rational{BigInt}`) is no longer exported (Nemo exports `QQ`).
"""
module SLV

import ...Algebra
import Nemo
using ..Polynomials: MultivariatePolynomial, polyvar, polyvars, vars, degree, ldegree, coeff, coefficients,
    from_coefficients, lcoeff, subs, evaluate, derivative, resultant, prem, rem_exact, divide_exact,
    divides, numer, isconstant, constant_value, sylvester_matrix, subresultant, PRS, content,
    primitive_part, univariate, multivariate
import ..Polynomials: bareiss_det
using ..RootIsolation: solve_1, solve_2, solve_h_2, isolate_real_roots, descartes_count, root_bound
using ....Arithmetic: Interval, ieval, sgn_intvl, RootOf, rootof, get_poly, get_multiplicity,
    get_degree, get_approximation, get_interval, get_left, get_right, get_midpoint, get_sgn_left,
    get_sgn_right, get_sgn_deriv, set_var!, is_rational, refine_once!, refine!, copy_rootof,
    sign_at_1, sign_at_2, is_leq, is_equal, is_geq, compare, is_in_list,
    compute_rational_in_between, print_list_algnum_1, print_list_algnum_2, fdisplay_1, fdisplay_2,
    simplest_rational_between, compare_by_refinement_only, compare_by_refinement_only_2,
    compare_rootof_rational, _msort, display
import ....Arithmetic

"""`Rational{BigInt}` (the coefficient type of the SLV port; public, not exported)."""
const QQ = Rational{BigInt}
public QQ
"""`MultivariatePolynomial{Nemo.QQMPolyRingElem,QQ}` (the polynomial type of the SLV port; deprecated name)."""
const MPoly = MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}
"""Positive rational content (SLV name; now `content`)."""
rcontent(p) = content(p)
"""Primitive integer polynomial (SLV name; now `primitive_part`)."""
primpart_int(p) = primitive_part(p)

export MPoly, polyvar, polyvars, vars, degree, coeff, coefficients, lcoeff, subs, evaluate,
       derivative, resultant, prem, divide_exact, numer, isconstant, constant_value
export Interval, sgn_intvl
export RootOf, rootof, get_poly, get_multiplicity, get_degree, get_approximation, get_interval,
       get_left, get_right, get_midpoint, get_sgn_left, get_sgn_right, get_sgn_deriv, set_var!,
       is_rational, refine_once!, refine!
export PRS
export sign_at_1, sign_at_2, is_leq, is_equal, is_geq, compare, is_in_list, solve_1, solve_2,
       solve_h_2, compute_rational_in_between, print_list_algnum_1, print_list_algnum_2,
       fdisplay_1, fdisplay_2

end # module SLV

"""
    alcyon.Algebra.Polynomials.Milne

Deprecated alias of the Milne port; the functions are in
`alcyon.Algebra.Polynomials.RootIsolation` (milne.jl).
"""
module Milne
using ..RootIsolation: solveMilne, computeVF, computeInitialBox, computePRS, subdiv2, per,
    computeVF_multires, MaxBoundRoots, _fresh
export solveMilne, computeVF, computeInitialBox, computePRS, subdiv2, per, computeVF_multires, MaxBoundRoots
end # module Milne

"""
    alcyon.Algebra.Polynomials.RootIsolationBranch

Deprecated alias of h sabri's code from the alcyon-lab RootIsolation branch: `SturmModule`,
`VincentModule` (in `alcyon.Algebra.Polynomials.RootIsolation`), `PolynomialUtility` (h sabri's
names for operations of `alcyon.Algebra.Polynomials` and `alcyon.Arithmetic`, defined here and
also bound as `alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility`) and
`AlgebraicNumber` (the continued fractions, now in `alcyon.Arithmetic`).
"""
module RootIsolationBranch
using ..RootIsolation: SturmModule, VincentModule

# PolynomialUtility: h sabri's polynomial helpers (RootIsolation, julia/src/PolynomialUtility/
# PolynomialUtility.jl; from consolidation step 2 until the reorganization by concept the file
# packages/Algebra/Polynomials/RootIsolation/polynomial_utility.jl, the module
# RootIsolation.PolynomialUtility). Reorganization by concept: every function here is h sabri's
# name for an operation of alcyon.Algebra.Polynomials or alcyon.Arithmetic, so the module is a
# compatibility module: the root bounds are in Polynomials/root_bounds.jl (kioustelidis_bound,
# cauchy_bound, cauchy_bound_II, positive_root_bounds), the conversions `_u` / `_back` are
# `univariate` / `_convert_like` (conversions.jl), the square-free part is squarefree_part, the
# number helpers are in alcyon.Arithmetic (numbers.jl). Sturm and Vincent call those directly.
# serializeVector (a coefficient vector as a string, for h sabri's data sets) is defined here
# (it was alcyon.Arithmetic.serializeVector from consolidation step 2 on; that name remains as a
# deprecated alias, bound below). The functions accept alcyon's UnivariatePolynomial and
# Polynomials.jl polynomials (the result is then a Polynomials.Polynomial{Rational{BigInt}}).
"""
    RootIsolation.PolynomialUtility

The polynomial helpers of h sabri's root isolation code (sign counts, synthetic division,
Taylor shifts, root bounds of Kioustelidis and Cauchy, ...), on alcyon's
`UnivariatePolynomial` and on Polynomials.jl polynomials: h sabri's names for operations of
`alcyon.Algebra.Polynomials` (`taylor_shift`, `reversal`, `reflection`, `squarefree_part`,
`sign_variations`, `kioustelidis_bound`, `cauchy_bound`, `cauchy_bound_II`,
`positive_root_bounds`) and of `alcyon.Arithmetic` (`gcdNumber`, `lcmNumber`, bit sizes,
`toIntegerCoefficients`). A compatibility module (defined in `RootIsolationBranch`).
"""
module PolynomialUtility

import Polynomials as PolynomialsJL
using ....Polynomials: UnivariatePolynomial, AbstractAlcyonPolynomial, coefficients, degree,
    leading_coefficient, taylor_shift, reversal, reflection, is_squarefree, var, univariate,
    squarefree_part, sign_variations, kioustelidis_bound, cauchy_bound, cauchy_bound_II,
    positive_root_bounds, constant_value, _convert_like
using .....Arithmetic: gcdNumber, lcmNumber, toIntegerCoefficients, getBitSizeOfCoefficient,
    getBitSizeOfVector

"""lcm of numbers (alcyon.Arithmetic.lcmNumber; the name of PolynomialUtility)"""
const lcm = lcmNumber

"""
    signCount(v) -- the number of sign changes in `v`, zeros skipped: h sabri's name for
`Polynomials.sign_variations` (it was `alcyon.Arithmetic.signCount` from consolidation step 2
until the reorganization by concept).
"""
signCount(v) = sign_variations(v)

# from src/Arithmetic/numbers.jl (serializeVector; h sabri, PolynomialUtility), moved back
# here in the reorganization by concept
"""    serializeVector(cfs) -- "c1, c2, ..." (the coefficient vectors of h sabri's data sets)"""
serializeVector(cfs) = join(map(item -> string(item), cfs), ", ")

"""
Gives the leading coefficient of polynomial
"""
leading(polynom::PolynomialsJL.AbstractPolynomial) = polynom[lastindex(polynom)]
leading(polynom::UnivariatePolynomial) = iszero(polynom) ? zero(Rational{BigInt}) : leading_coefficient(polynom)

"""
Divides polynomial to (x-a) and gives the quotient and the remainder
"""
function syntheticDivision(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}, a)
  u = univariate(polynom)
  q, r = divrem(u, UnivariatePolynomial([-a, 1], var(u)))
  return _convert_like(q, polynom), Rational{BigInt}(constant_value(r))
end

"""
Divides polynomial to divisor and return minus of remainder polynomial
"""
minusRemainder(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial},
               divisor::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) =
  _convert_like(-rem(univariate(polynom), univariate(divisor)), polynom)

"""
Checks whether polynomial is squarefree
"""
isSquareFree(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) = is_squarefree(univariate(polynom))

"""
Square-free part p / gcd(p, p') (the name is the original one; it is not a factorization):
h sabri's name of `Polynomials.squarefree_part` (monic result)
"""
squareFreeFactorization(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) =
    _convert_like(squarefree_part(univariate(polynom)), polynom)

"""
Converts to monic polynomial
"""
toMonic(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) =
    (u = univariate(polynom); _convert_like(u / leading_coefficient(u), polynom))

"""
Returns the (monic) gcd of two input polynomials
"""
gcd(polynom1::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial},
    polynom2::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) =
  _convert_like(Base.gcd(univariate(polynom1), univariate(polynom2)), polynom1)

"""
Long division: (quotient, remainder), or nothing if the divisor has a larger degree
"""
function divide(dividend::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial},
                divisor::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial})
  u, w = univariate(dividend), univariate(divisor)
  degree(u) < degree(w) && return nothing
  q, r = divrem(u, w)
  return _convert_like(q, dividend), _convert_like(r, dividend)
end

"""
Divides polynomial by X assuming constant coefficient is zero
"""
divideX(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) =
  (u = univariate(polynom); _convert_like(UnivariatePolynomial(coefficients(u)[2:end], var(u)), polynom))

"""
Calculates p(x+a)
"""
transformation(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}, a) =
    _convert_like(taylor_shift(univariate(polynom), a), polynom)
"""
Calculates p(1/x)
"""
revPolynomial(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) = _convert_like(reversal(univariate(polynom)), polynom)
"""
Calculates p(1/(x+a))
"""
revTransformation(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}, a) = transformation(revPolynomial(polynom), a)
"""
Calculates p(-x)
"""
minusPolynomial(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) =
    _convert_like(reflection(univariate(polynom)), polynom)

"""
Calculates lower bound (reciprocal of reverse polynomial upper bound): the Kioustelidis bound
of the positive roots, `Polynomials.kioustelidis_bound`
"""
Kioustelidis_Float(poly::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) = kioustelidis_bound(univariate(poly))

"""the lower bound of the positive roots, `Polynomials.positive_root_bounds(p)[1]`"""
PLB(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) = positive_root_bounds(univariate(polynom))[1]

"""the upper bound of the positive roots (the Kioustelidis bound rounded up)"""
PUB(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) = ceil(BigInt, kioustelidis_bound(univariate(polynom)))

"""the second Cauchy bound of the roots, `Polynomials.cauchy_bound_II`"""
cauchyII_Float(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) = cauchy_bound_II(univariate(polynom))

"""the Cauchy bound of the roots, `Polynomials.cauchy_bound`, as a `BigFloat`"""
cauchyI_Float(polynom::Union{UnivariatePolynomial,PolynomialsJL.AbstractPolynomial}) = BigFloat(cauchy_bound(univariate(polynom)))

end # module PolynomialUtility

"""
    RootIsolationBranch.AlgebraicNumber

Deprecated alias: h sabri's continued fractions, now in `alcyon.Arithmetic`
(`Operation` is `alcyon.Arithmetic.CFOperation`).
"""
module AlgebraicNumber
using .....Arithmetic: ContinuedFraction, CFOperation, to_rational, compute, compute_next_convergent,
    isZero, add, subtract, multiply, divide, getCFGenericParameter, iteration_limit_to_rational
const Operation = CFOperation
export ContinuedFraction
end # module AlgebraicNumber

end # module RootIsolationBranch

# h sabri's PolynomialUtility keeps its path alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility
# (RootIsolation exports the name; the module is defined above, after RootIsolation is loaded)
Core.eval(RootIsolation, :(const PolynomialUtility = $(RootIsolationBranch.PolynomialUtility)))
# deprecated alias: alcyon.Arithmetic.serializeVector (consolidation step 2 until the
# reorganization by concept) is PolynomialUtility.serializeVector
Core.eval(parentmodule(_Algebra).Arithmetic,
          :(const serializeVector = $(RootIsolationBranch.PolynomialUtility.serializeVector)))
