# Rational parametric curves t -> (p1(t)/q1(t), ..., pn(t)/qn(t)): the Curve type,
# parametrization (with reparametrization when there is a point at infinity), properness and
# proper reparametrization (algorithm of Sonia Perez-Diaz), and the example curves.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin:
#  - Christina Katsamaki, PTOPO (Maple), https://github.com/zafeirakopoulos/PTOPO; Julia port
#    (2026-11-20) in packages/Geometry/PTOPO/src/PTOPO.jl, moved onto alcyon's polynomial types
#    in consolidation step 2. Consolidation step 3 (2026) split that file by concept: the curve
#    code is here, the topology algorithm in ptopo.jl (module alcyon.Geometry.PTOPO, which
#    re-exports these names). The functions below are moved unchanged, apart from QQ ->
#    QQRat (alcyon.Algebra.Polynomials' Rational{BigInt}; PTOPO's alias QQ is local to it).
#    mgcd (multivariate gcd) is not in the Maple code, which used Maple's gcd.
#
# A Curve also stores the data that PTOPO computes about the curve (poles, singular points,
# extreme points, topology); see ptopo.jl.

export Curve, parametrization, is_proper, make_proper, is_there_point_at_infinity,
    get_phi, get_assoc

# ---------------------------------------------------------------------------
# Data

# Box2D: the axis-aligned bounding box (Maple submodule Box2D), now alcyon.Arithmetic.Box2D

"""
    Curve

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
    NP::Vector{MPoly}
    DP::Vector{MPoly}
    h::Vector{MPoly}
    p_inf::Union{Nothing,Vector{QQRat}}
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

_log(c::Curve, args...) = c.verbose && print(args...)

# ---------------------------------------------------------------------------
# Multivariate gcd (needed for properness).  Not part of the Maple code, where
# Maple's built-in gcd is used.

"""    mgcd(a, b) -> MPoly
Greatest common divisor in Q[vars] (primitive PRS, recursive on the variables),
normalised to integer coefficients with content 1."""
function mgcd(a::MPoly, b::MPoly)
    iszero(a) && return _normalize(b)
    iszero(b) && return _normalize(a)
    vs = union(vars(a), vars(b))
    isempty(vs) && return MPoly(1)
    v = vs[1]
    if length(vs) == 1
        return _normalize(multivariate(gcd(univariate(a, v), univariate(b, v))))
    end
    degree(a, v) == 0 && return mgcd(a, _content(b, v))
    degree(b, v) == 0 && return mgcd(b, _content(a, v))
    ca, cb = _content(a, v), _content(b, v)
    pa, pb = divide_exact(a, ca), divide_exact(b, cb)
    degree(pa, v) < degree(pb, v) && ((pa, pb) = (pb, pa))
    while true
        r = prem(pa, pb, v)[1]
        if iszero(r)
            break
        elseif degree(r, v) == 0
            pb = MPoly(1); break
        end
        pa, pb = pb, divide_exact(r, _content(r, v))
    end
    g = degree(pb, v) > 0 ? divide_exact(pb, _content(pb, v)) : MPoly(1)
    _normalize(mgcd(ca, cb) * g)
end
function _content(p::MPoly, v::Symbol)
    g = MPoly()
    for c in coefficients(p, v)
        g = mgcd(g, c)
        isconstant(g) && !iszero(g) && return MPoly(1)
    end
    g
end
function _normalize(p::MPoly)
    iszero(p) && return p
    q = primitive_part(p)
    leading_coefficient(q) < 0 ? -q : q
end

# ---------------------------------------------------------------------------
# Rational functions in one variable

function _reduce(num::MPoly, den::MPoly, T::Symbol)
    iszero(den) && error("zero denominator")
    iszero(num) && return MPoly(), MPoly(1)
    g = multivariate(gcd(univariate(num, T), univariate(den, T)))
    num, den = divide_exact(num, g), divide_exact(den, g)
    # integer coefficients, positive leading coefficient of the denominator
    cs = filter(!iszero, vcat(coefficients(univariate(num, T)), coefficients(univariate(den, T))))
    l = reduce(lcm, denominator.(cs))
    gg = reduce(gcd, numerator.(cs .* l))
    num, den = num * (l // gg), den * (l // gg)
    if constant_value(lcoeff(den, T)) < 0
        num, den = -num, -den
    end
    num, den
end

_evalq(p::MPoly, T::Symbol, r) = constant_value(subs(p, T => QQRat(r)))
_phi_at(c::Curve, r) = [_evalq(c.NP[i], c.T, r) / _evalq(c.DP[i], c.T, r) for i in 1:c.n]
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
    c = Curve(T, S, 0, MPoly[], MPoly[], MPoly[], nothing, nothing, RootOf[], RootOf[], RootOf[],
              RootOf[], RootOf[], RootOf[], RootOf[], Vector{RootOf}[], Vector{Float64}[],
              Vector{Int}[], Vector{Vector{Int}}[], Int[], Int[], verbose)
    initialize!(c, MPoly.(collect(p)), MPoly.(collect(q)); t0)
end
parametrization(phi::AbstractVector{<:Tuple}; kw...) =
    parametrization([f[1] for f in phi], [f[2] for f in phi]; kw...)

function initialize!(c::Curve, p1::Vector{MPoly}, q1::Vector{MPoly}; t0 = nothing)
    T, S = c.T, c.S
    if is_there_point_at_infinity(p1, q1, T)
        _log(c, "\t \t  There is a point at infinity. We reparametrize.... \n\n \n")
        p, q = random_reparametrization(p1, q1, T; t0)
    else
        p, q = p1, q1
    end
    c.n = length(p)
    NP = MPoly[]; DP = MPoly[]
    for i in 1:c.n
        a, b = _reduce(p[i], q[i], T)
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
    all(degree(MPoly(p[i]), T) <= degree(MPoly(q[i]), T) for i in eachindex(p))

# f((t0*T+1)/(T-t0)) * (T-t0)^d
function _homsubs(f::MPoly, T::Symbol, t0, d::Int)
    Tv = polyvar(T)
    cs = coefficients(f, T)
    r = MPoly()
    for k in 0:length(cs)-1
        r = r + cs[k+1] * (t0 * Tv + 1)^k * (Tv - t0)^(d - k)
    end
    r
end

function random_reparametrization(p::Vector{MPoly}, q::Vector{MPoly}, T::Symbol; t0 = nothing)
    t0 = t0 === nothing ? rand(1:15) : t0
    Tv = polyvar(T)
    P = MPoly[]; Q = MPoly[]
    for i in eachindex(p)
        dp, dq = max(degree(p[i], T), 0), max(degree(q[i], T), 0)
        a = _homsubs(p[i], T, t0, dp); b = _homsubs(q[i], T, t0, dq)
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
is_proper(c::Curve) = degree(_gcd_h(c)) <= 0

"""
    make_proper(c) -> (Q, (Ck, Cl))

Algorithm of Sonia Perez-Diaz: a proper reparametrization `Q` (list of
`(numerator, denominator)` pairs in `T`) and `R = Ck/Cl` with `phi = Q o R`.
"""
function make_proper(c::Curve)
    T, S = c.T, c.S
    Sv, Tv = polyvar(S), polyvar(T)
    TH = _gcd_h(c) * (Sv - Tv)
    m = degree(TH, S)
    m == 1 && return [(c.NP[i], c.DP[i]) for i in 1:c.n], (Tv, MPoly(1))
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
    Q = Tuple{MPoly,MPoly}[]
    for i in 1:c.n
        L = resultant(X * c.DP[i] - c.NP[i], G, T)
        a = coeff(L, xs, m - 1); b = coeff(L, xs, m)
        # K = -a / b / m, a rational function of S; then S -> T
        push!(Q, _reduce(subs(-a, S => Tv), subs(b * m, S => Tv), T))
    end
    Q, (Ck, Cl)
end

get_phi(c::Curve) = [(c.NP[i], c.DP[i]) for i in 1:c.n]
get_assoc(c::Curve) = c.h

# ---------------------------------------------------------------------------
# Examples

"""    example(n) -> (p, q)   the examples of the Maple module (in the variable t)."""
function example(n::Integer)
    t = polyvar(:t)
    curves = [
        ([t^5 * (2t - 1), (2t - 1)^3], [t^7, t^7]),
        ([t^2 + 1, MPoly(1)], [t^4 + 1, t^3]),
        ([(t^2 - 1) * (t^4 - 1 + 9t^2), -(t^8 - 2t^6 + 2t^2 - 1 - 54t^4)], [9t^2 * (t^2 + 1), 27 * (t^2 + 1) * t^3]),
        ([44 + 37t^3 - 23t^2 + 87t, 95 - 61t^3 - 8t^2 - 29t], [10 + 29t^3 + 98t^2 - 23t, 40 + 11t^3 - 49t^2 - 47t]),
        ([(t^2 - 1) * (t^4 - 1 + 9t^2), -(t^8 - 2t^6 + 2t^2 - 1 - 54t^4)], [9t^2 * (t^2 + 1), 27 * (t^2 + 1) * t^3]),
        ([3t^4 + 4t^3 + 32t^2 + 28t + 99, (t^2 + t + 7)^3], [(t^2 + t + 7) * (t^2 + 1), (t + 6) * (t^2 + 1)^2]),
    ]
    curves[n]
end
