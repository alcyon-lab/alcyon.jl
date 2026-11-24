# alcyon.Arithmetic (src/Arithmetic): exact real arithmetic and symbolic values.
#   intervals.jl               exact rational intervals (Interval) and boxes (Box2D)
#   numbers.jl                 integer / rational helpers (gcdNumber, lcmNumber, bit sizes,
#                              primitive_integer_vector, ...)
#   real_algebraic_numbers.jl  real algebraic numbers as isolating intervals (RootOf): compare,
#                              sign_at_1, sign_at_2, refine
#   continued_fractions.jl     continued fractions (ContinuedFraction, Gosper arithmetic,
#                              convergents, continued_fraction, simplest_rational_between)
#   expressions.jl             expressions: symbols, substitute, evaluate, getIndices,
#                              getSymbols, ...; the arithmetic on expressions (2026, from the
#                              dissolved alcyon.Symbolic)
#   symbolic.jl                Symbolic{D}: elements of the domain D with symbols (parameters),
#                              their arithmetic, affine forms (2026: alcyon.Symbolic's Value
#                              merged with the tag Symbolic{D})
# Authors: the SLV port (Julia port of the Maple library SLV, original author not recorded;
# ported 2026 for alcyon): Interval, RootOf, compare, sign_at_1/2, simplest_rational_between;
# h sabri (RootIsolation): ContinuedFraction (AlgebraicNumber), convergents, number helpers;
# Christina Katsamaki (PTOPO): Box2D. Gathered here in consolidation step 2 (2026).
# İsmail Tapan (his Polyhedral Omega implementation: Value, now Symbolic{D}; symbols,
# substitute), Gizem Sungu (the expression utilities of the gizem branch), moved here in 2026.
# See docs/src/Arithmetic/index.md (the documentation).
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
intervals and boxes ([`Interval`](@ref), [`Box2D`](@ref)); integer and rational helpers;
symbolic values [`Symbolic`](@ref)`{D}` (elements of the domain `D` with parameters: arithmetic,
`substitute`, `evaluate`, affine forms) and expression utilities.
"""
module Arithmetic

using Printf
using StaticArrays: MArray
import AbstractAlgebra
const AA = AbstractAlgebra
using ..Algebra.Polynomials
import ..Algebra.Polynomials
using ..Algebra.Polynomials: MPoly, UPoly, evaluate
using ..Algebra: QQRat                      # the exact rationals (src/Algebra/symbols.jl)
import ..Algebra
# the symbolic values (symbolic.jl, expressions.jl; alcyon.Symbolic until 2026): `symbols` and
# `evaluate` of expressions are methods of the generic functions of the polynomials
import ..Algebra.Polynomials: symbols, evaluate

export QQRat                                # re-exported from alcyon.Algebra
export Interval, ieval, sgn_intvl, width, midpoint, Box2D, intervals, coordinates
export gcdNumber, lcmNumber, toIntegerCoefficients, getBitSizeOfCoefficient, getBitSizeOfVector,
    primitive_integer_vector
# signCount and serializeVector (exported here from consolidation step 2 on) are deprecated
# aliases since the reorganization by concept (h sabri's names are in
# RootIsolation.PolynomialUtility): see numbers.jl
export RootOf, rootof, get_poly, get_multiplicity, get_degree, get_approximation, get_interval,
       get_left, get_right, get_midpoint, get_sgn_left, get_sgn_right, get_sgn_deriv, set_var!,
       is_rational, refine_once!, refine!, copy_rootof, sort_algebraic
export sign_at_1, sign_at_2, is_leq, is_equal, is_geq, compare, is_in_list,
       compute_rational_in_between, print_list_algnum_1, print_list_algnum_2, fdisplay_1, fdisplay_2
export ContinuedFraction, CFOperation, to_rational, compute, compute_next_convergent, isZero,
       recursiveFraction, getConvergents, getInterval, convergents, continued_fraction,
       simplest_rational_between

include("intervals.jl")
include("numbers.jl")
include("real_algebraic_numbers.jl")
include("continued_fractions.jl")
# 2026: the symbolic values Symbolic{D} and their expressions (the module alcyon.Symbolic,
# src/Symbolic, dissolved: value.jl and expressions.jl moved here with git mv)
include("expressions.jl")
include("symbolic.jl")
include("integer_valued.jl")   # polynomial normal form, binomial basis, fixed divisors (2026)
export polynomial_form, polynomial_simplify, binomial_basis, from_binomial_basis, is_integer_valued,
    fixed_divisor

println("Using package Arithmetic.")
end # module Arithmetic
