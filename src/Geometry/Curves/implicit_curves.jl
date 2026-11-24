# Implicit curves (placeholder; consolidation step 4).
#
# Part of alcyon.Geometry.Curves (module file src/Geometry/Curves/Curves.jl). To be
# populated later with:
#  - implicit plane and space curves, given by polynomial equations f(x, y) = 0 or
#    f_1 = ... = f_k = 0 in (x, y, z, ...);
#  - implicitization of parametric curves (parametric_curves.jl): the implicit equation(s) of
#    t -> (p_1(t)/q_1(t), ..., p_n(t)/q_n(t)), e.g. for plane curves by the resultant
#    res_t(x q_1(t) - p_1(t), y q_2(t) - p_2(t)) (up to a power of the degree of the
#    parametrization when it is not proper);
#  - conversion between the implicit and parametric forms (parametrization of rational
#    implicit curves).
# Candidates already in the code, NOT moved yet: parametric_curves.jl computes resultants in
# make_proper (resultant(x*q_i(T) - p_i(T), G, T), the proper reparametrization) and in
# compute_isolated_points (resultant(h_1, h_2, s)); neither computes the implicit equation of
# the curve itself.
#
# Author: consolidation step 4 (2026), skeleton for alcyon (Zafeirakis Zafeirakopoulos's
# request).

"""
    ImplicitCurve(equations, vars)
    ImplicitCurve(f, vars)

A curve given implicitly by polynomial equations `equations[1] = ... = equations[k] = 0`
(alcyon's `MultivariatePolynomial`s) in the variables `vars` (Symbols): one equation for a
plane curve, more for a space curve. (Placeholder of the implicit-curve concept; see
implicit_curves.jl.)
"""
struct ImplicitCurve
    equations::Vector{MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}}
    vars::Vector{Symbol}
    function ImplicitCurve(equations::AbstractVector, vars::AbstractVector{Symbol})
        eqs = MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}[MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(f)
                                                                    for f in equations]
        isempty(eqs) && throw(ArgumentError("an implicit curve needs at least one equation"))
        extra = setdiff(union((Polynomials.vars(f) for f in eqs)...), vars)
        isempty(extra) || throw(ArgumentError("the equations use variables $extra not in $vars"))
        return new(eqs, collect(vars))
    end
end
ImplicitCurve(f, vars::AbstractVector{Symbol}) = ImplicitCurve([f], vars)
ImplicitCurve(f; vars::AbstractVector{Symbol} = Polynomials.vars(MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(f))) =
    ImplicitCurve([f], vars)

equations(c::ImplicitCurve) = c.equations
Base.show(io::IO, c::ImplicitCurve) =
    print(io, "ImplicitCurve(", join(string.(c.equations, " = 0"), ", "), " in ", c.vars, ")")

"""
    implicitize(c::ParametricCurve) -> ImplicitCurve

The implicit equation(s) of a parametric curve. Not implemented yet (placeholder of
consolidation step 4): it throws an error.
"""
implicitize(c::Curve) = error("implicitize: not implemented yet (implicitization of parametric " *
    "curves is planned for alcyon.Geometry.Curves, see src/Geometry/Curves/implicit_curves.jl)")
