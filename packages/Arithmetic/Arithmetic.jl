# alcyon.Arithmetic (packages/Arithmetic): exact real arithmetic.
#   intervals.jl               exact rational intervals (Interval) and boxes (Box2D)
#   numbers.jl                 integer / rational helpers (gcdNumber, lcmNumber, bit sizes, ...)
#   real_algebraic_numbers.jl  real algebraic numbers as isolating intervals (RootOf): compare,
#                              sign_at_1, sign_at_2, refine
#   continued_fractions.jl     continued fractions (ContinuedFraction, Gosper arithmetic,
#                              convergents, continued_fraction, simplest_rational_between)
# Authors: the SLV port (Julia port of the Maple library SLV, original author not recorded;
# ported 2026 for alcyon): Interval, RootOf, compare, sign_at_1/2, simplest_rational_between;
# h sabri (RootIsolation): ContinuedFraction (AlgebraicNumber), convergents, number helpers;
# Christina Katsamaki (PTOPO): Box2D. Gathered here in consolidation step 2 (2026).
# See doc/src/arithmetic.md (the documentation).
#
# Arithmetic depends on alcyon.Algebra.Polynomials (the defining polynomials), so it is loaded
# after alcyon.Algebra; the root-isolation algorithms, which return RootOf numbers, are loaded
# after it (see src/alcyon.jl).

"""
    alcyon.Arithmetic

Exact real arithmetic: real algebraic numbers in two representations, isolating intervals
([`RootOf`](@ref): `compare`, `sign_at_1`, `sign_at_2`, `refine!`) and continued fractions
([`ContinuedFraction`](@ref), lazy, with Gosper's arithmetic), with conversions
(`continued_fraction(alpha, n)`, `ContinuedFraction(alpha)`, `rootof(r)`); exact rational
intervals and boxes ([`Interval`](@ref), [`Box2D`](@ref)); integer and rational helpers.
"""
module Arithmetic

using Printf
using StaticArrays: MArray
import AbstractAlgebra
const AA = AbstractAlgebra
import Polynomials as PolynomialsJL        # the Polynomials.jl package (ContinuedFraction(::Polynomial))
using ..Algebra.Polynomials
import ..Algebra.Polynomials
using ..Algebra.Polynomials: MPoly, UPoly, evaluate
using ..Algebra: QQRat                      # the exact rationals (packages/Algebra/symbols.jl)

export QQRat                                # re-exported from alcyon.Algebra
export Interval, ieval, sgn_intvl, width, midpoint, Box2D, intervals, coordinates
export gcdNumber, lcmNumber, toIntegerCoefficients, getBitSizeOfCoefficient, getBitSizeOfVector
# signCount and serializeVector (exported here from consolidation step 2 on) are deprecated
# aliases since the reorganization by concept (h sabri's names are in
# RootIsolation.PolynomialUtility): see numbers.jl
export RootOf, rootof, get_poly, get_multiplicity, get_degree, get_approximation, get_interval,
       get_left, get_right, get_midpoint, get_sgn_left, get_sgn_right, get_sgn_deriv, set_var!,
       is_rational, refine_once!, refine!, copy_rootof
export sign_at_1, sign_at_2, is_leq, is_equal, is_geq, compare, is_in_list,
       compute_rational_in_between, print_list_algnum_1, print_list_algnum_2, fdisplay_1, fdisplay_2
export ContinuedFraction, CFOperation, to_rational, compute, compute_next_convergent, isZero,
       recursiveFraction, getConvergents, getInterval, convergents, continued_fraction,
       simplest_rational_between

include("intervals.jl")
include("numbers.jl")
include("real_algebraic_numbers.jl")
include("continued_fractions.jl")

println("Using package Arithmetic.")
end # module Arithmetic
