# The former module paths of the polynomial subpackages, as aliases (deprecated). Part of
# alcyon.Algebra.Polynomials, loaded with RootIsolation (second loading stage).
# Written in consolidation step 2 (2026): the code of these modules now lives in
# alcyon.Algebra.Polynomials (polynomials), alcyon.Algebra.Polynomials.RootIsolation (root
# isolation) and alcyon.Arithmetic (algebraic numbers, intervals, continued fractions); these
# modules only re-export it, so that existing code keeps working:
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

using ...Algebra: QQRat
using ..Polynomials: MPoly, UPoly, polyvar, polyvars, vars, degree, ldegree, coeff, coefficients,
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
const QQ = QQRat
public QQ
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

Deprecated alias of h sabri's code from the alcyon-lab RootIsolation branch:
`PolynomialUtility`, `SturmModule`, `VincentModule` (now in
`alcyon.Algebra.Polynomials.RootIsolation`) and `AlgebraicNumber` (the continued fractions,
now in `alcyon.Arithmetic`).
"""
module RootIsolationBranch
using ..RootIsolation: PolynomialUtility, SturmModule, VincentModule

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
