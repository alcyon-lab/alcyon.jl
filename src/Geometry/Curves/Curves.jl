# alcyon.Geometry.Curves (src/Geometry/Curves): curves.
#   parametric_curves.jl rational parametric curves and their topology (PTOPO: parametric
#                        curve topology; Christina Katsamaki's Maple package, Julia port 2026)
#   implicit_curves.jl   implicit curves, implicitization (placeholder)
# Consolidation step 4 (2026): this nested module replaces packages/Geometry/curves.jl (step 3,
# in alcyon.Geometry) and packages/Geometry/ptopo.jl (module alcyon.Geometry.PTOPO, now a
# deprecated alias module defined in Geometry.jl). Consolidation step 5: the drawing of the
# topology graph (drawing.jl: draw, draw_svg) moved to alcyon.Visualization
# (src/Visualization/curves.jl). See docs/src/Geometry/Curves/index.md (the documentation) for the credits.

"""
    alcyon.Geometry.Curves

Curves: rational parametric curves (`Curve` = `ParametricCurve`, `parametrization`,
`is_proper`, `make_proper`) and the topology of plane parametric curves (PTOPO: `topology`,
`compute_points`, poles, cusps, double, extreme, isolated and boundary points); implicit
curves (`ImplicitCurve`; `implicitize` is not implemented yet). The topology graph is drawn by
`alcyon.Visualization` (`draw`, `draw_svg`, `visualize`).
"""
module Curves

using Printf
import ...Algebra.Polynomials as Polynomials
import ...Algebra
import Nemo
using ...Algebra.Polynomials: MultivariatePolynomial, UnivariatePolynomial, polyvar, vars, degree, coeff, coefficients,
    lcoeff, subs, resultant, prem, divide_exact, numer, isconstant, constant_value, evaluate,
    univariate, multivariate, squarefree_factorization, primitive_part, leading_coefficient, mgcd,
    normalize_fraction, mobius_substitution, complex_roots
using ...Algebra.Polynomials.RootIsolation: solve_1, solve_h_2
using ...Arithmetic: RootOf, compare, is_equal, is_in_list, sign_at_1, compute_rational_in_between,
    get_midpoint, get_approximation, refine!, Box2D, sort_algebraic

# the parametric curve, its parametrization and properness (the step-3 names of alcyon.Geometry)
export Curve, ParametricCurve, parametrization, is_proper, make_proper,
    is_there_point_at_infinity, get_phi, get_assoc, curve_example, point_at
# the topology of plane parametric curves (formerly alcyon.Geometry.PTOPO)
export compute_points, get_box, topology, isolated_points, point_at_infinity, poles,
    extreme_points, cusps, double_points, boundary_points, point_summary
# implicit curves (placeholder)
export ImplicitCurve, implicitize

include("parametric_curves.jl")
include("implicit_curves.jl")

end # module Curves
