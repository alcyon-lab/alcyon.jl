# Real root isolation with Vincent's theorem (continued fractions, VAS).
# Part of alcyon.Algebra.Polynomials.RootIsolation.
# Authors and origin: h sabri, RootIsolation (hsabri75/rootisolation julia/src/Vincent/Vincent.jl,
# this file, moved with git mv; the copy of the alcyon-lab RootIsolation branch was
# byte-identical and is removed): the module VincentModule.
# Consolidation step 2 (2026): VincentModule works on alcyon's UnivariatePolynomial (and on
# Polynomials.jl polynomials, converted); the convergent helpers recursiveFraction,
# getConvergents and getInterval moved to alcyon.Arithmetic (continued_fractions.jl) and are
# re-exported here; the partial quotients are BigInts (were Int128); `vincent(p)` gives the
# intervals in the common format of RootIsolation. The upstream file included
# benchmark/FileUtility.jl, which it did not use. Bugs fixed: a root at 0 was lost (only x = 1
# was tested), and the input is made square-free first.

"""
    RootIsolation.VincentModule

Real root isolation by the continued fraction method (Vincent-Akritas-Strzeboński), by
h sabri: `Vincent(p)` (sorted intervals `[a, b]`, `[r, r]` for an exact root, `1//0` for
infinity), `findIntervals`, `sortIntervals`, and the convergents `getConvergents`,
`getInterval`, `recursiveFraction`.
"""
module VincentModule

import Polynomials as PolynomialsJL
using ...Polynomials: UnivariatePolynomial, AbstractAlcyonPolynomial, degree, derivative, evaluate,
    divide_exact, sign_variations, univariate, var, squarefree_part
using ..PolynomialUtility
import ..PolynomialUtility
using .....Arithmetic: recursiveFraction, getConvergents, getInterval
using .....Citation: cite    # the papers implemented here, cited inside the functions

const PJPoly = PolynomialsJL.AbstractPolynomial

"""
CF (VAS) algorithm.
  """
function findIntervals(polynom::UnivariatePolynomial, cf::Vector{<:Number}, intervals::Vector{Vector{Number}}, sign::Int)
  count_sign_changes = sign_variations(polynom)
  if (count_sign_changes == 0)
    return
  elseif (count_sign_changes == 1)
    addedInterval = getInterval(cf, sign)
    push!(intervals, addedInterval)
    return
  end
  isOneRoot = (evaluate(polynom, 1) == 0)
  if (isOneRoot)
    cf_root_1 = deepcopy(cf)
    cf_root_1[end] = cf_root_1[end] + 1
    root_corresponding_to_1 = getConvergents(cf_root_1)[2] * sign
    pq, rem = PolynomialUtility.syntheticDivision(polynom, 1)
    if (rem == 0)
      polynom = pq
    end
    push!(intervals, [root_corresponding_to_1, root_corresponding_to_1])
  end
  lowerbound = PolynomialUtility.PLB(polynom)
  if lowerbound > 1
    modifiedlb = lowerbound - 1
    polynom = PolynomialUtility.transformation(polynom, modifiedlb)
    cf[end] = cf[end] + modifiedlb
  end
  polynom01 = PolynomialUtility.revTransformation(polynom, 1)
  cf01 = deepcopy(cf)
  push!(cf01, 1)
  polynom1inf = PolynomialUtility.transformation(polynom, 1)
  cf1inf = deepcopy(cf)
  cf1inf[end] = cf1inf[end] + 1
  findIntervals(polynom01, cf01, intervals, sign)
  findIntervals(polynom1inf, cf1inf, intervals, sign)
end

"""
Sorts isolation intervals
  """
function sortIntervals(intervals::Vector{Vector{T}}) where {T<:Number}
  for i = 1:lastindex(intervals)
    if (intervals[i][1] > intervals[i][2])
      temp = intervals[i][1]
      intervals[i][1] = intervals[i][2]
      intervals[i][2] = temp
    end
  end
  sort!(intervals, lt=(x, y) -> ((x[1] < y[1]) | ((x[1] == y[1]) & (x[2] < y[2]))))
end

"""
Calculates (+ and -) root isolation intervals of polynomial using CF (VAS) method
(the continued fractions method of Vincent, Akritas and Strzeboński,
[DBLP:conf/casc/AkritasSV07](@cite)).
  """
function Vincent(polynom::UnivariatePolynomial)
  cite("DBLP:conf/casc/AkritasSV07")   # the continued fractions (VAS) method
  intervals = Vector{Vector{Number}}()
  # consolidation step 2: square-free part first (repeated roots are reported once)
  degree(polynom) > 0 && (polynom = squarefree_part(polynom))   # Polynomials.squarefree_part (was inline)
  # fixed in consolidation step 2: a root at 0 was lost (findIntervals only tests x = 1)
  if degree(polynom) > 0 && evaluate(polynom, 0) == 0
    push!(intervals, [0 // 1, 0 // 1])
    while degree(polynom) > 0 && evaluate(polynom, 0) == 0
      polynom = PolynomialUtility.divideX(polynom)
    end
  end
  cf = [BigInt(0)]
  sign = 1
  findIntervals(polynom, cf, intervals, sign)
  for interval in intervals
    if (interval[1] == interval[2])
      pq, rem = PolynomialUtility.syntheticDivision(polynom, interval[1])
      if (rem == 0)
        polynom = pq
      end
    end
  end
  polynom_minus = PolynomialUtility.minusPolynomial(polynom)
  cf_minus = [BigInt(0)]
  sign = -1
  findIntervals(polynom_minus, cf_minus, intervals, sign)
  sortIntervals(intervals)
  return intervals
end
Vincent(polynom::PJPoly) = Vincent(PolynomialUtility._u(polynom))
Vincent(polynom::AbstractAlcyonPolynomial) = Vincent(univariate(polynom))

end # module VincentModule

"""
    vincent(p) -> Vector{Tuple{Rational{BigInt},Rational{BigInt}}}

The real roots of the univariate polynomial `p`, isolated by the continued fraction method
(h sabri's `Vincent`), in the common format of RootIsolation: sorted, disjoint, `(r, r)` for
an exact rational root, the open interval `(a, b)` otherwise (infinite endpoints replaced by a
root bound).
"""
function vincent(p::AbstractAlcyonPolynomial)
    u = UPoly(univariate(p))
    degree(u) <= 0 && return Tuple{QQRat,QQRat}[]
    return _normalize_intervals(VincentModule.Vincent(u), u)
end
