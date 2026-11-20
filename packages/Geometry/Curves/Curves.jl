# alcyon.Geometry.Curves (packages/Geometry/Curves): curves.
#   ParametricCurves.jl  rational parametric curves and their topology (PTOPO: parametric
#                        curve topology; Christina Katsamaki's Maple package, Julia port 2026)
#   ImplicitCurves.jl    implicit curves, implicitization (placeholder)
#   drawing.jl           draw / draw_svg of the topology graph (moves to alcyon.Visualization
#                        in consolidation step 5)
# Consolidation step 4 (2026): this nested module replaces packages/Geometry/curves.jl (step 3,
# in alcyon.Geometry) and packages/Geometry/ptopo.jl (module alcyon.Geometry.PTOPO, now a
# deprecated alias module defined in Geometry.jl). See README.md for the credits.

"""
    alcyon.Geometry.Curves

Curves: rational parametric curves (`Curve` = `ParametricCurve`, `parametrization`,
`is_proper`, `make_proper`) and the topology of plane parametric curves (PTOPO: `topology`,
`compute_points`, poles, cusps, double, extreme, isolated and boundary points, `draw`,
`draw_svg`); implicit curves (`ImplicitCurve`; `implicitize` is not implemented yet).
"""
module Curves

using Printf
import ...Algebra.Polynomials as Polynomials
using ...Algebra.Polynomials: MPoly, UPoly, QQRat, polyvar, vars, degree, coeff, coefficients,
    lcoeff, subs, resultant, prem, divide_exact, numer, isconstant, constant_value, evaluate,
    univariate, multivariate, squarefree_factorization, primitive_part, leading_coefficient, mgcd
using ...Algebra.Polynomials.RootIsolation: solve_1, solve_h_2
using ...Arithmetic: RootOf, compare, is_equal, is_in_list, sign_at_1, compute_rational_in_between,
    get_midpoint, get_approximation, refine!, Box2D, _msort

# the parametric curve, its parametrization and properness (the step-3 names of alcyon.Geometry)
export Curve, ParametricCurve, parametrization, is_proper, make_proper,
    is_there_point_at_infinity, get_phi, get_assoc, curve_example
# the topology of plane parametric curves (formerly alcyon.Geometry.PTOPO)
export compute_points, get_box, topology, isolated_points, point_at_infinity, poles,
    extreme_points, cusps, double_points, boundary_points, point_summary
# drawing (moves to alcyon.Visualization in step 5)
export draw, draw_svg
# implicit curves (placeholder)
export ImplicitCurve, implicitize

include("ParametricCurves.jl")
include("ImplicitCurves.jl")
include("drawing.jl")   # consolidation step 5: moves to alcyon.Visualization

end # module Curves
