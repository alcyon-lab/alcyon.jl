# Parametric curves and their topology (PTOPO: parametric curve topology).
#
# Rational parametric curves t -> (p1(t)/q1(t), ..., pn(t)/qn(t)): the Curve type
# (`ParametricCurve`), parametrization (with reparametrization when there is a point at
# infinity), properness and proper reparametrization (algorithm of Sonia Perez-Diaz), the
# example curves; and the topology of plane curves: poles, point at infinity, cusps, double
# points, extreme points, isolated points, intersections with a bounding box, and the graph
# (segments) describing the topology.
#
# Part of alcyon.Geometry.Curves (module file src/Geometry/Curves/Curves.jl). Authors and
# origin:
#  - Christina Katsamaki, PTOPO (Maple), https://github.com/zafeirakopoulos/PTOPO (the
#    algorithms, the Maple module's state variables, the examples).
#  - The Julia port (2026-11-20), packages/Geometry/PTOPO/src/PTOPO.jl; mgcd was written for
#    the port (Maple used its own gcd).
#  - Consolidation step 2 (2026): moved onto the polynomial types of alcyon.Algebra.Polynomials,
#    the real algebraic numbers of alcyon.Arithmetic (RootOf, Box2D) and the solvers of
#    alcyon.Algebra.Polynomials.RootIsolation (formerly all in the SLV port); the coefficient
#    type QQ is Rational{BigInt} (Rational{BigInt}; the name QQ only in the PTOPO alias module since the
#    concept-placement pass).
#  - Consolidation step 3 (2026): split by concept into packages/Geometry/curves.jl (the curve
#    code, in alcyon.Geometry) and packages/Geometry/ptopo.jl (the topology, module
#    alcyon.Geometry.PTOPO).
#  - Consolidation step 4 (2026): this file is the former ptopo.jl (moved with git mv) with the
#    former curves.jl merged in (so `git log --follow -C` / `git blame -C -C` find both); the
#    module wrapper of PTOPO is gone, the functions are part of alcyon.Geometry.Curves;
#    mgcd, content(p, v) and normalize are in alcyon.Algebra.Polynomials; draw and draw_svg
#    were in drawing.jl, since consolidation step 5 in alcyon.Visualization
#    (src/Visualization/curves.jl).
#    alcyon.Geometry.PTOPO remains as a deprecated alias module (Geometry.jl).
#  - Reorganization by concept: the helpers that are not about curves moved out:
#    _reduce -> Polynomials.normalize_fraction, _homsubs -> Polynomials.mobius_substitution,
#    _complex_roots -> Polynomials.complex_roots (numerical_roots.jl), _sortalg ->
#    Arithmetic.sort_algebraic; _evalq and _cevalq were Polynomials.evaluate.
#
# The functions are moved unchanged.

using ...Citation: cite      # the papers implemented here, cited inside the functions

# PTOPO's name QQ for the coefficient type Rational{BigInt} (Rational{BigInt}) was `const QQ = Rational{BigInt}` here;
# since the concept-placement pass it is defined only in the deprecated alias module
# alcyon.Geometry.PTOPO (Geometry.jl), and this file writes Rational{BigInt}.

"""
    Curve
# ---------------------------------------------------------------------------
# Data

# Box2D: the axis-aligned bounding box (Maple submodule Box2D), now alcyon.Arithmetic.Box2D


State of a PTOPO computation (the module variables of the Maple code):
`T, S` variable names, `n` dimension, `NP, DP` numerators/denominators of `phi`,
`h` associated polynomials, `p_inf` point at infinity, `box`, `Ht` parameters of
the solutions of the h-system, `Pt` poles, `Dt` double points, `Ct` cusps,
`Et` extreme points, `Bdt` intersections with the box, `Tt` all sorted parameters,
`Sq` parameter sequences (topology), `IP_lst` isolated points, and the index
lists `idxSt, idxSPt, idxDt, idxCt`.
"""
mutable struct Curve
    T::Symbol
    S::Symbol
    n::Int
    NP::Vector{MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}}
    DP::Vector{MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}}
    h::Vector{MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}}
    p_inf::Union{Nothing,Vector{Rational{BigInt}}}
    box::Union{Nothing,Box2D}
    Ht::Vector{RootOf}
    Pt::Vector{RootOf}
    Dt::Vector{RootOf}
    Ct::Vector{RootOf}
    Et::Vector{RootOf}
    Bdt::Vector{RootOf}
    Tt::Vector{RootOf}
    Sq::Vector{Vector{RootOf}}
    IP_lst::Vector{Vector{Float64}}
    idxSt::Vector{Vector{Int}}
    idxSPt::Vector{Vector{Vector{Int}}}
    idxDt::Vector{Int}
    idxCt::Vector{Int}
    verbose::Bool
end

"""    ParametricCurve -- the name of `Curve` that says what it is (consolidation step 4)"""
const ParametricCurve = Curve

_log(c::Curve, args...) = c.verbose && print(args...)

# ---------------------------------------------------------------------------
# Multivariate gcd (needed for properness): `mgcd`, and the helpers `_content(p, v)` and
# `_normalize(p)`, were written here for the PTOPO port; since consolidation step 4 they are
# alcyon.Algebra.Polynomials.mgcd, content(p, v) and normalize (src/Algebra/Polynomials/
# multivariate.jl).

# ---------------------------------------------------------------------------
# Rational functions in one variable: the lowest terms of num/den (`_reduce`, written here for
# the PTOPO port) is alcyon.Algebra.Polynomials.normalize_fraction (multivariate.jl) since the
# reorganization by concept.

# from `_phi_at` of this file (the PTOPO port, Christina Katsamaki's PTOPO; Julia port 2026),
# made public as `point_at` in the concept-placement pass (2026); the RootOf method replaces
# the `coords` helper of the Curves tests and Visualization's `_par` (the helper _evalq(p, T, r)
# was evaluate(p, T => Rational{BigInt}(r)) of alcyon.Algebra.Polynomials, called directly since the
# reorganization by concept)
"""
    point_at(c::Curve, t) -> Vector{Rational{BigInt}}
    point_at(c::Curve, t::RootOf; width = big"1e-30") -> Vector{Float64}

The point φ(t) = (p_1(t)/q_1(t), …, p_n(t)/q_n(t)) of the parametric curve `c` at the parameter
`t` (not a pole of `c`).

For an integer or rational `t` the point is exact: a vector of `Rational{BigInt}` (`Rational{BigInt}`).
For a real algebraic number `t::RootOf` it is an approximation: the isolating interval of `t`
is first refined in place until it is no wider than `width` (`refine!(t; width)`; `width =
nothing` does not refine), then φ is evaluated exactly at its midpoint and converted to
`Float64`.
"""
point_at(c::Curve, t) = [evaluate(c.NP[i], c.T => Rational{BigInt}(t)) / evaluate(c.DP[i], c.T => Rational{BigInt}(t)) for i in 1:c.n]
function point_at(c::Curve, t::RootOf; width = big"1e-30")
    width === nothing || refine!(t; width = width)
    return Float64.(point_at(c, get_midpoint(t)))
end
# ---------------------------------------------------------------------------
# Initialization

"""
    parametrization(p, q; T = :t, S = :s, t0 = nothing, verbose = true) -> Curve
    parametrization(phi::Vector{<:Tuple}; ...)    # phi[i] = (numerator, denominator)

Set the parametrization `phi = [p[1]/q[1], ..., p[n]/q[n]]` (polynomials in
`T`).  If there is a point at infinity the curve is reparametrized with
`T -> (t0*T + 1)/(T - t0)`, with `t0` random in 1..15 unless given.  If the
parametrization is not proper it is made proper (algorithm of Perez-Diaz).
"""
function parametrization(p::AbstractVector, q::AbstractVector; T::Symbol = :t, S::Symbol = :s,
                         t0 = nothing, verbose::Bool = true)
    c = Curve(T, S, 0, MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}[], MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}[],
              MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}[], nothing, nothing, RootOf[], RootOf[], RootOf[],
              RootOf[], RootOf[], RootOf[], RootOf[], Vector{RootOf}[], Vector{Float64}[],
              Vector{Int}[], Vector{Vector{Int}}[], Int[], Int[], verbose)
    initialize!(c, MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}.(collect(p)),
                MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}.(collect(q)); t0)
end
parametrization(phi::AbstractVector{<:Tuple}; kw...) =
    parametrization([f[1] for f in phi], [f[2] for f in phi]; kw...)

function initialize!(c::Curve, p1::Vector{MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}},
                     q1::Vector{MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}}; t0 = nothing)
    T, S = c.T, c.S
    if is_there_point_at_infinity(p1, q1, T)
        _log(c, "\t \t  There is a point at infinity. We reparametrize.... \n\n \n")
        p, q = random_reparametrization(p1, q1, T; t0)
    else
        p, q = p1, q1
    end
    c.n = length(p)
    NP = MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}[]
    DP = MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}[]
    for i in 1:c.n
        a, b = normalize_fraction(p[i], q[i], T)
        push!(NP, a); push!(DP, b)
    end
    for i in 1:c.n
        (isconstant(NP[i]) && isconstant(DP[i])) && error("***  One of the coordinates is a constant...***")
    end
    c.NP, c.DP = NP, DP
    # h_i(s, t) = (p_i(t) q_i(s) - p_i(s) q_i(t)) / (s - t)
    Sv, Tv = polyvar(S), polyvar(T)
    c.h = [numer(divide_exact(NP[i] * subs(DP[i], T => Sv) - subs(NP[i], T => Sv) * DP[i], Sv - Tv))
           for i in 1:c.n]
    if is_proper(c)
        _log(c, "\n ----****---- The parametrization is  proper  ----****---- \n")
    else
        _log(c, "\n ----****---- The parametrization is NOT proper  ----****---- \n")
        Q, _ = make_proper(c)
        _log(c, "        The new parametrization is ", join(["($a)/($b)" for (a, b) in Q], ", "), " \n")
        return initialize!(c, [a for (a, _) in Q], [b for (_, b) in Q]; t0)
    end
    c
end

"""true if every coordinate has deg p_i <= deg q_i (the curve has an affine point at T = infinity)."""
is_there_point_at_infinity(p::AbstractVector, q::AbstractVector, T::Symbol = :t) =
    all(degree(MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(p[i]), T) <= degree(MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(q[i]), T)
        for i in eachindex(p))

# f((t0*T+1)/(T-t0)) * (T-t0)^d: the helper _homsubs of the PTOPO port is
# alcyon.Algebra.Polynomials.mobius_substitution with (a, b, c, d) = (t0, 1, 1, -t0) since the
# reorganization by concept
"""
    random_reparametrization(p, q, T; t0 = rand(1:15)) -> (P, Q)

The parametrization `(p_i/q_i)(T)` of a curve reparametrized by the Möbius transformation
`T -> (t0 T + 1)/(T - t0)`: the numerators and denominators are substituted and multiplied by
`(T - t0)^d` (`d` the degree), the one of lower degree by a further power of `(T - t0)`, so that
`P_i/Q_i` is the same curve. PTOPO applies it when the curve has a point at infinity
(`is_there_point_at_infinity`): after it the parameter `T = ∞` is an ordinary point of the
curve, `T = t0` the former point at infinity. Returns the new numerators `P` and denominators
`Q`.
"""
function random_reparametrization(p::Vector{MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}},
                                  q::Vector{MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}}, T::Symbol; t0 = nothing)
    cite("DBLP:journals/jsc/KatsamakiRTZ23"); cite("DBLP:conf/issac/KatsamakiRTZ20")   # PTOPO
    t0 = t0 === nothing ? rand(1:15) : t0
    Tv = polyvar(T)
    P = MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}[]
    Q = MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}[]
    for i in eachindex(p)
        dp, dq = max(degree(p[i], T), 0), max(degree(q[i], T), 0)
        a = mobius_substitution(p[i], T, (t0, 1, 1, -t0); degree = dp)
        b = mobius_substitution(q[i], T, (t0, 1, 1, -t0); degree = dq)
        if dp >= dq
            push!(P, a); push!(Q, b * (Tv - t0)^(dp - dq))
        else
            push!(P, a * (Tv - t0)^(dq - dp)); push!(Q, b)
        end
    end
    P, Q
end

function _gcd_h(c::Curve)
    g = c.h[1]
    for i in 2:c.n
        g = mgcd(g, c.h[i])
    end
    g
end

"""Properness test: the gcd of the associated polynomials is constant."""
function is_proper(c::Curve)
    cite("DBLP:journals/jsc/KatsamakiRTZ23"); cite("DBLP:conf/issac/KatsamakiRTZ20")
    cite("DBLP:journals/cagd/Perez-Diaz06")   # properness: the gcd of the associated polynomials
    return degree(_gcd_h(c)) <= 0
end

"""
    make_proper(c) -> (Q, (Ck, Cl))

Algorithm of Sonia Perez-Diaz [DBLP:journals/cagd/Perez-Diaz06](@cite): a proper
reparametrization `Q` (list of `(numerator, denominator)` pairs in `T`) and `R = Ck/Cl` with
`phi = Q o R`.
"""
function make_proper(c::Curve)
    cite("DBLP:journals/cagd/Perez-Diaz06")
    T, S = c.T, c.S
    Sv, Tv = polyvar(S), polyvar(T)
    TH = _gcd_h(c) * (Sv - Tv)
    m = degree(TH, S)
    m == 1 && return [(c.NP[i], c.DP[i]) for i in 1:c.n], (Tv, MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(1))
    CoeffList = [coeff(TH, S, i) for i in 0:m]
    idx = nothing
    for i in 1:length(CoeffList)-1
        for j in i+1:length(CoeffList)
            if degree(mgcd(CoeffList[i], CoeffList[j])) == 0
                idx = (i, j); break
            end
        end
        idx === nothing || break
    end
    idx === nothing && error("make_proper: no coprime pair of coefficients found")
    Ck, Cl = CoeffList[idx[1]], CoeffList[idx[2]]
    G = Sv * Cl - Ck
    xs = Symbol("_x_ptopo")
    X = polyvar(xs)
    Q = Tuple{MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ},MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}}[]
    for i in 1:c.n
        L = resultant(X * c.DP[i] - c.NP[i], G, T)
        a = coeff(L, xs, m - 1); b = coeff(L, xs, m)
        # K = -a / b / m, a rational function of S; then S -> T
        push!(Q, normalize_fraction(subs(-a, S => Tv), subs(b * m, S => Tv), T))
    end
    Q, (Ck, Cl)
end

"""    get_phi(c::Curve) -> [(p_1, q_1), ...]   the (proper) parametrization `phi = p ./ q` of the curve"""
get_phi(c::Curve) = [(c.NP[i], c.DP[i]) for i in 1:c.n]
"""    get_assoc(c::Curve) -> [h_1(s, t), ...]   the associated polynomials `h_i = p_i(s) q_i(t) - p_i(t) q_i(s)` (divided by `s - t`)"""
get_assoc(c::Curve) = c.h

# ---------------------------------------------------------------------------
# Examples

"""    example(n) -> (p, q)   the examples of the Maple module (in the variable t); exported as
`curve_example` (consolidation step 4: `example` is too generic a name to export)."""
function example(n::Integer)
    t = polyvar(:t)
    curves = [
        ([t^5 * (2t - 1), (2t - 1)^3], [t^7, t^7]),
        ([t^2 + 1, MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(1)], [t^4 + 1, t^3]),
        ([(t^2 - 1) * (t^4 - 1 + 9t^2), -(t^8 - 2t^6 + 2t^2 - 1 - 54t^4)], [9t^2 * (t^2 + 1), 27 * (t^2 + 1) * t^3]),
        ([44 + 37t^3 - 23t^2 + 87t, 95 - 61t^3 - 8t^2 - 29t], [10 + 29t^3 + 98t^2 - 23t, 40 + 11t^3 - 49t^2 - 47t]),
        ([(t^2 - 1) * (t^4 - 1 + 9t^2), -(t^8 - 2t^6 + 2t^2 - 1 - 54t^4)], [9t^2 * (t^2 + 1), 27 * (t^2 + 1) * t^3]),
        ([3t^4 + 4t^3 + 32t^2 + 28t + 99, (t^2 + t + 7)^3], [(t^2 + t + 7) * (t^2 + 1), (t + 6) * (t^2 + 1)^2]),
    ]
    curves[n]
end
"""    curve_example(n) -> (p, q)   the `n`-th example curve of the PTOPO Maple module (`n` in 1:6), in the variable `t`"""
curve_example(n::Integer) = example(n)

# ---------------------------------------------------------------------------
# Topology of plane curves (formerly ptopo.jl, module PTOPO)

# (_sortalg, the sort of real algebraic numbers, is alcyon.Arithmetic.sort_algebraic since the
# reorganization by concept)

# ---------------------------------------------------------------------------
# Points of interest

"""Compute poles, point at infinity, double points, cusps, extreme points,
intersections with the bounding box, the sorted parameter list `Tt` and the
isolated points (Maple `compute_points`; PTOPO [DBLP:journals/jsc/KatsamakiRTZ23](@cite))."""
function compute_points(c::Curve)
    cite("DBLP:journals/jsc/KatsamakiRTZ23"); cite("DBLP:conf/issac/KatsamakiRTZ20")
    c.n == 2 || error("PTOPO: the topology is only ported for plane curves (n = 2)")
    compute_poles(c)
    compute_point_at_infinity(c)
    compute_double_points_and_cusps(c)
    compute_extreme_points(c)
    compute_intersections_with_box_2(c)
    tL = unique(vcat(c.idxCt, c.idxDt))
    c.Tt = sort_algebraic(vcat(c.Pt, c.Bdt, c.Et, [c.Ht[i] for i in tL]))
    compute_isolated_points(c)
    c
end

function compute_poles(c::Curve)
    _log(c, " * Computing the poles... ")
    c.Pt = solve_1(prod(c.DP))
    foreach(p -> p.other = "p", c.Pt)
    _log(c, "                           -- END\n")
end

function compute_point_at_infinity(c::Curve)
    _log(c, " * Computing point at infinity... ")
    if is_there_point_at_infinity(c.NP, c.DP, c.T)
        c.p_inf = [degree(c.NP[i], c.T) < degree(c.DP[i], c.T) ? Rational{BigInt}(0) :
                   constant_value(lcoeff(c.NP[i], c.T)) / constant_value(lcoeff(c.DP[i], c.T)) for i in 1:c.n]
    end
    _log(c, "                   -- END\n")
end

"""
    compute_double_points_and_cusps(c::Curve)

PTOPO's singular points of the curve `c`: the real solutions `(s, t)` of the system of the
associated polynomials `h_1(s, t) = h_2(s, t) = 0` (`c.Ht`, their parameters), without the
poles; a solution with `s = t` is a cusp, one with `s ≠ t` a double point (two parameters, one
point). Fills `c.Ht`, `c.idxSt`, the groups of parameters of the same singular point
`c.idxSPt`, the cusps `c.Ct` / `c.idxCt` and the double points `c.Dt` / `c.idxDt`.
"""
function compute_double_points_and_cusps(c::Curve)
    cite("DBLP:journals/jsc/KatsamakiRTZ23"); cite("DBLP:conf/issac/KatsamakiRTZ20")   # PTOPO
    _log(c, " * Computing cusps and double points... ")
    PP, c.Ht = solve_h_2(c.h[1:2], c.S, c.T)
    # Keep only one of [a, b] and [b, a]
    p2 = Vector{Int}[]
    for x in PP
        any(y -> (x[1] == y[2] && x[2] == y[1]) || x == y, p2) || push!(p2, x)
    end
    # We should NOT consider the poles for singular (special) points.
    c.idxSt = [x for x in p2 if !any(p -> compare(p, c.Ht[x[1]]) == 0, c.Pt)]
    # Categorize w.r.t. the first coordinate, then merge groups sharing a parameter.
    groups = Vector{Vector{Int}}[]
    for x in c.idxSt
        k = findfirst(g -> g[1][1] == x[1], groups)
        k === nothing ? push!(groups, [x]) : push!(groups[k], x)
    end
    merged = true
    while merged
        merged = false
        for i in 1:length(groups), j in i+1:length(groups)
            if !isempty(intersect(reduce(vcat, groups[i]), reduce(vcat, groups[j])))
                append!(groups[i], groups[j]); deleteat!(groups, j)
                merged = true; break
            end
        end
    end
    c.idxSPt = groups
    c.idxDt = unique(reduce(vcat, [x for x in c.idxSt if x[1] != x[2]]; init = Int[]))
    c.idxCt = unique(reduce(vcat, [x for x in c.idxSt if x[1] == x[2]]; init = Int[]))
    c.Ct = [c.Ht[i] for i in c.idxCt]
    c.Dt = [c.Ht[i] for i in c.idxDt]
    for p in c.idxSPt
        for i in unique(reduce(vcat, [x for x in p if x[1] == x[2]]; init = Int[]))
            c.Ht[i].other *= "c"
        end
        for i in unique(reduce(vcat, [x for x in p if x[1] != x[2]]; init = Int[]))
            c.Ht[i].other *= "d"
        end
    end
    _log(c, "             -- END\n")
end

"""
    compute_extreme_points(c::Curve)

PTOPO's extreme points of the curve `c`: the parameters where a coordinate has a critical point,
the real roots of `h_i(t, t)` (the associated polynomials on the diagonal `s = t`), sorted and
without the poles, cusps and double points. Fills `c.Et`.
"""
function compute_extreme_points(c::Curve)
    cite("DBLP:journals/jsc/KatsamakiRTZ23"); cite("DBLP:conf/issac/KatsamakiRTZ20")   # PTOPO
    _log(c, " * Computing extreme points... ")
    Et = RootOf[]
    for hi in c.h
        append!(Et, solve_1(subs(hi, c.S => polyvar(c.T))))
    end
    foreach(e -> e.other = "e", Et)
    U = RootOf[]
    for e in Et
        any(u -> is_equal(u, e), U) || push!(U, e)
    end
    U = sort_algebraic(U)
    # exclude the poles, the cusps and the double points
    c.Et = [e for e in U if !is_in_list(e, c.Pt) && !is_in_list(e, c.Ct) && !is_in_list(e, c.Dt)]
    _log(c, "                      -- END\n")
end

# ---------------------------------------------------------------------------
# Bounding box

function compute_bounding_box(c::Curve)
    _log(c, " * Computing intersections with bounding box 2D... ")
    LSP = Vector{Rational{BigInt}}[]
    pushpt!(r) = all(!iszero(evaluate(d, c.T => Rational{BigInt}(r))) for d in c.DP) && push!(LSP, point_at(c, r))
    if !isempty(c.Pt)
        pushpt!(get_midpoint(c.Pt[1]) - 1)       # a rational before the first pole
        for i in 1:length(c.Pt)-1
            pushpt!(compute_rational_in_between(c.Pt[i], c.Pt[i+1])[1])
        end
        pushpt!(get_midpoint(c.Pt[end]) + 1)     # a rational after the last pole
    end
    foreach(e -> pushpt!(get_midpoint(e)), c.Et)
    foreach(g -> pushpt!(get_midpoint(c.Ht[g[1][1]])), c.idxSPt)
    isempty(LSP) && push!(LSP, zeros(Rational{BigInt}, c.n))   # (Maple would fail on an empty list)
    mx, Mx = extrema(p[1] for p in LSP)
    my, My = extrema(p[2] for p in LSP)
    r = 1
    c.box = Box2D(floor(mx) - r, ceil(Mx) + r, floor(my) - r, ceil(My) + r)
    _log(c, "  -- END\n")
end

"""
    compute_intersections_with_box_2(c::Curve)

PTOPO's intersections of a plane curve `c` with its bounding box: computes the box
(`compute_bounding_box`: it contains the extreme and singular points, and points between the
poles) and the parameters where the curve crosses one of its four sides, with the other
coordinate strictly inside the side. Fills `c.box` and `c.Bdt` (sorted).
"""
function compute_intersections_with_box_2(c::Curve)
    cite("DBLP:journals/jsc/KatsamakiRTZ23"); cite("DBLP:conf/issac/KatsamakiRTZ20")   # PTOPO
    compute_bounding_box(c)
    NP, DP, box = c.NP, c.DP, c.box
    ftop = NP[2] - box.top * DP[2]
    fbot = NP[2] - box.bottom * DP[2]
    fleft = NP[1] - box.left * DP[1]
    fright = NP[1] - box.right * DP[1]
    # roots of pol whose other coordinate is strictly inside the box
    function side(pol, sqpoly, fa, fb, sa, sb)
        L = RootOf[]
        for t in solve_1(pol)
            t.other = "b"
            sq = sign_at_1(sqpoly, t)
            (sign_at_1(fa, t) * sq * sa > 0 && sign_at_1(fb, t) * sq * sb > 0) && push!(L, t)
        end
        L
    end
    Lt = side(fleft, DP[2], ftop, fbot, -1, 1)
    Rt = side(fright, DP[2], ftop, fbot, -1, 1)
    Ttop = side(ftop, DP[1], fleft, fright, 1, -1)
    Bt = side(fbot, DP[1], fleft, fright, 1, -1)
    c.Bdt = sort_algebraic(vcat(Lt, Rt, Bt, Ttop))
end

# ---------------------------------------------------------------------------
# Isolated points (numerical, as in the Maple code which uses fsolve(..., complex))

# (_complex_roots, the Aberth-Ehrlich iteration for the complex roots of a univariate
# polynomial, is alcyon.Algebra.Polynomials.complex_roots (numerical_roots.jl), and _cevalq, the
# Horner evaluation at a complex point, is Polynomials.evaluate, since the reorganization by
# concept)

"""Numerical computation of the isolated points: real points `phi(t)` reached by
non-real parameters `t` (roots of `resultant(h1, h2, s)`)."""
function compute_isolated_points(c::Curve; eps = 1e-10)
    cite("DBLP:journals/jsc/KatsamakiRTZ23"); cite("DBLP:conf/issac/KatsamakiRTZ20")   # PTOPO
    R = resultant(c.h[1], c.h[2], c.S)
    c.IP_lst = Vector{Float64}[]
    (iszero(R) || isconstant(R)) && return c.IP_lst
    setprecision(BigFloat, 256) do
        NPu = [univariate(f, c.T) for f in c.NP]; DPu = [univariate(f, c.T) for f in c.DP]
        for (g, _) in squarefree_factorization(UnivariatePolynomial{Nemo.QQPolyRingElem,Algebra.QQ}(univariate(R, c.T))),
            tt in complex_roots(g)
            abs(imag(tt)) < 1e-30 && continue                # real parameter
            ev = [evaluate(NPu[i], tt) / evaluate(DPu[i], tt) for i in 1:c.n]
            if all(abs(imag(v)) < eps for v in ev)
                pt = Float64.(real.(ev))
                any(q -> maximum(abs.(q .- pt)) < 1e-8, c.IP_lst) || push!(c.IP_lst, pt)
            end
        end
    end
    c.IP_lst
end

# ---------------------------------------------------------------------------
# Printing.  Each function prints (when verbose) and returns the data:
# a list of (parameter, exact coordinates at the interval midpoint).

function print_list_points(io::IO, c::Curve, L, str)
    for t in L
        coords = Float64.(point_at(c, get_midpoint(t)))
        @printf(io, "%s : [ %+10.6f, %+10.6f],   t: %+10.6f   %s\n", str, coords[1], coords[2],
                get_approximation(t), t.other)
    end
end
_pts(c::Curve, L) = [(t, point_at(c, get_midpoint(t))) for t in L]

"""    poles(c::Curve; io = stdout) -- the parameters (`RootOf`) of the poles of a plane curve after `topology`; printed when `c.verbose`"""
function poles(c::Curve; io::IO = stdout)
    if c.verbose
        println(io, "* Poles:  ")
        foreach(t -> @printf(io, "%s :  t: %+10.6f   %s\n", "", get_approximation(t), t.other), c.Pt)
    end
    c.Pt
end
"""    point_at_infinity(c::Curve; io = stdout) -- the point at infinity (coordinates) or `nothing`; printed when `c.verbose`"""
function point_at_infinity(c::Curve; io::IO = stdout)
    if c.p_inf !== nothing && c.verbose
        println(io, "* Point at infinity:")
        @printf(io, "%s : [ %+10.6f, %+10.6f]\n", "", Float64(c.p_inf[1]), Float64(c.p_inf[2]))
    end
    c.p_inf
end
function _printed(c, io, title, L)
    c.verbose && (println(io, title); print_list_points(io, c, L, ""))
    _pts(c, L)
end
"""    extreme_points(c::Curve; io = stdout) -> [(t, (x, y)), ...]   the extreme points (parameter, coordinates at the interval midpoint); printed when `c.verbose`"""
extreme_points(c::Curve; io::IO = stdout) = _printed(c, io, "* Extreme points:", c.Et)
"""    boundary_points(c::Curve; io = stdout) -> [(t, (x, y)), ...]   the intersections with the bounding box"""
boundary_points(c::Curve; io::IO = stdout) = _printed(c, io, "* Boundary points:", c.Bdt)
"""    cusps(c::Curve; io = stdout) -> [(t, (x, y)), ...]   the cusps"""
cusps(c::Curve; io::IO = stdout) = _printed(c, io, "* Cusps:", c.Ct)
"""    double_points(c::Curve; io = stdout) -> [(t, (x, y)), ...]   the double (multiple) points, one entry per parameter"""
double_points(c::Curve; io::IO = stdout) = _printed(c, io, "* Double points:", c.Dt)
"""    isolated_points(c::Curve; io = stdout) -- the isolated real points (found numerically, not certified)"""
function isolated_points(c::Curve; io::IO = stdout)
    if c.verbose
        println(io, "* Isolated points:")
        foreach(p -> @printf(io, "%s : [ %+10.6f, %+10.6f]    i\n", "", p[1], p[2]), c.IP_lst)
    end
    c.IP_lst
end
"""    point_summary(c::Curve; io = stdout) -- print every kind of point of interest (isolated, at infinity, poles, extreme, boundary, cusps, double points)"""
function point_summary(c::Curve; io::IO = stdout)
    isolated_points(c; io); point_at_infinity(c; io); poles(c; io); extreme_points(c; io)
    boundary_points(c; io); cusps(c; io); double_points(c; io)
    nothing
end

"""    get_box(c::Curve) -- the bounding box `[xmin, xmax, ymin, ymax]` used by the topology computation"""
get_box(c::Curve) = c.box

# ---------------------------------------------------------------------------
# Topology

"""
    topology(c) -> Vector{Vector{RootOf}}

Compute all points and split the sorted parameters at the poles into sequences
`Sq`; consecutive parameters of a sequence bound a topologically trivial arc. The algorithm
of PTOPO [DBLP:journals/jsc/KatsamakiRTZ23](@cite), [DBLP:conf/issac/KatsamakiRTZ20](@cite)
(the Maple package: [DBLP:journals/cca/KatsamakiRTZ20](@cite)).
"""
function topology(c::Curve)
    cite("DBLP:journals/jsc/KatsamakiRTZ23"); cite("DBLP:conf/issac/KatsamakiRTZ20"); cite("DBLP:journals/cca/KatsamakiRTZ20")
    _log(c, "* Compute topology... \n")
    compute_points(c)
    Sq = Vector{RootOf}[]
    cur = RootOf[]
    for a in c.Tt
        if a.other == "p"
            push!(Sq, cur); cur = RootOf[]
        else
            push!(cur, a)
        end
    end
    push!(Sq, cur)
    Sq = filter(!isempty, Sq)
    # Check if we should merge the first and the last subsequence
    if length(Sq) > 1
        nb1 = count(s -> s.other == "b", Sq[1])
        nb2 = count(s -> s.other == "b", Sq[end])
        if nb1 == 1 && nb2 == 1
            Sq[1] = sort_algebraic(vcat(Sq[1], Sq[end]))
            pop!(Sq)
        end
    end
    c.Sq = Sq
    _log(c, "-- END topology\n")
    Sq
end
topology(p::AbstractVector, q::AbstractVector; kw...) = (c = parametrization(p, q; kw...); topology(c); c)
