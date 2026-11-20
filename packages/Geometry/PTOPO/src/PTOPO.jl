# Julia port of PTOPO (Maple) by Christina Katsamaki, https://github.com/zafeirakopoulos/PTOPO. Ported 2026-11-20.
#
# Topology of rational parametric plane curves: poles, point at infinity,
# cusps, multiple (double) points, extreme points, isolated points, intersections
# with a bounding box, and the graph (segments) describing the topology.
# Uses the SLV package (real algebraic numbers).
# Consolidation step 2 (2026): moved onto the polynomial types of alcyon.Algebra.Polynomials, the
# real algebraic numbers of alcyon.Arithmetic (RootOf) and the solvers of
# alcyon.Algebra.Polynomials.RootIsolation (formerly all in the SLV port); Box2D moved to
# alcyon.Arithmetic (re-exported here); the coefficient type QQ is Rational{BigInt} (QQRat).

"""
    PTOPO

Topology of parametric curves `t -> (p1(t)/q1(t), p2(t)/q2(t))`.  The Maple
module keeps its state in module variables; here the state lives in a
[`Curve`](@ref) object returned by [`parametrization`](@ref) and passed to the
other functions.  Only plane curves are supported for the topology.
"""
module PTOPO

using Printf
# alcyon integration: the polynomials, algebraic numbers and solvers of alcyon (formerly the
# in-tree SLV port, alcyon.Algebra.Polynomials.SLV)
using ...Algebra.Polynomials: MPoly, UPoly, QQRat, polyvar, vars, degree, coeff, coefficients, lcoeff, subs,
           resultant, prem, divide_exact, numer, isconstant, constant_value, evaluate, univariate,
           multivariate, squarefree_factorization, primitive_part, leading_coefficient
using ...Algebra.Polynomials.RootIsolation: solve_1, solve_h_2
using ...Arithmetic: RootOf, compare, is_equal, is_in_list, sign_at_1, compute_rational_in_between,
           get_midpoint, get_approximation, refine!, Box2D, _msort
const QQ = QQRat

export Curve, Box2D, parametrization, is_proper, make_proper, is_there_point_at_infinity,
       compute_points, get_phi, get_assoc, get_box, topology, draw, draw_svg, isolated_points,
       point_at_infinity, poles, extreme_points, cusps, double_points, boundary_points,
       point_summary, example, mgcd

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
    p_inf::Union{Nothing,Vector{QQ}}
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

_evalq(p::MPoly, T::Symbol, r) = constant_value(subs(p, T => QQ(r)))
_phi_at(c::Curve, r) = [_evalq(c.NP[i], c.T, r) / _evalq(c.DP[i], c.T, r) for i in 1:c.n]
_par(t::RootOf) = get_midpoint(t)
_par(t) = QQ(t)
_label(t::RootOf) = t.other
_label(t) = "o"
_sortalg(v) = _msort(v, (a, b) -> compare(a, b) == -1)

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

# ---------------------------------------------------------------------------
# Points of interest

"""Compute poles, point at infinity, double points, cusps, extreme points,
intersections with the bounding box, the sorted parameter list `Tt` and the
isolated points (Maple `compute_points`)."""
function compute_points(c::Curve)
    c.n == 2 || error("PTOPO.jl: the topology is only ported for plane curves (n = 2)")
    compute_poles(c)
    compute_point_at_infinity(c)
    compute_double_points_and_cusps(c)
    compute_extreme_points(c)
    compute_intersections_with_box_2(c)
    tL = unique(vcat(c.idxCt, c.idxDt))
    c.Tt = _sortalg(vcat(c.Pt, c.Bdt, c.Et, [c.Ht[i] for i in tL]))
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
        c.p_inf = [degree(c.NP[i], c.T) < degree(c.DP[i], c.T) ? QQ(0) :
                   constant_value(lcoeff(c.NP[i], c.T)) / constant_value(lcoeff(c.DP[i], c.T)) for i in 1:c.n]
    end
    _log(c, "                   -- END\n")
end

function compute_double_points_and_cusps(c::Curve)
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

function compute_extreme_points(c::Curve)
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
    U = _sortalg(U)
    # exclude the poles, the cusps and the double points
    c.Et = [e for e in U if !is_in_list(e, c.Pt) && !is_in_list(e, c.Ct) && !is_in_list(e, c.Dt)]
    _log(c, "                      -- END\n")
end

# ---------------------------------------------------------------------------
# Bounding box

function compute_bounding_box(c::Curve)
    _log(c, " * Computing intersections with bounding box 2D... ")
    LSP = Vector{QQ}[]
    pushpt!(r) = all(!iszero(_evalq(d, c.T, r)) for d in c.DP) && push!(LSP, _phi_at(c, r))
    if !isempty(c.Pt)
        pushpt!(get_midpoint(c.Pt[1]) - 1)       # a rational before the first pole
        for i in 1:length(c.Pt)-1
            pushpt!(compute_rational_in_between(c.Pt[i], c.Pt[i+1])[1])
        end
        pushpt!(get_midpoint(c.Pt[end]) + 1)     # a rational after the last pole
    end
    foreach(e -> pushpt!(get_midpoint(e)), c.Et)
    foreach(g -> pushpt!(get_midpoint(c.Ht[g[1][1]])), c.idxSPt)
    isempty(LSP) && push!(LSP, zeros(QQ, c.n))   # (Maple would fail on an empty list)
    mx, Mx = extrema(p[1] for p in LSP)
    my, My = extrema(p[2] for p in LSP)
    r = 1
    c.box = Box2D(floor(mx) - r, ceil(Mx) + r, floor(my) - r, ceil(My) + r)
    _log(c, "  -- END\n")
end

function compute_intersections_with_box_2(c::Curve)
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
    c.Bdt = _sortalg(vcat(Lt, Rt, Bt, Ttop))
end

# ---------------------------------------------------------------------------
# Isolated points (numerical, as in the Maple code which uses fsolve(..., complex))

function _complex_roots(u::UPoly; prec::Int = 256, maxiter::Int = 2000)
    p = coefficients(u)      # dense ascending coefficients (consolidation step 2)
    n = degree(u)
    n <= 0 && return Complex{BigFloat}[]
    setprecision(BigFloat, prec) do
        a = [Complex{BigFloat}(BigFloat(x)) for x in p] ./ BigFloat(p[end])
        R = 1 + maximum(abs.(a[1:end-1]))
        z = [R * cis(2 * BigFloat(pi) * (k + BigFloat(1) / 4) / n) for k in 0:n-1]
        f(x) = foldr((cc, acc) -> acc * x + cc, a)
        df(x) = foldr((k, acc) -> acc * x + k * a[k+1], 1:n; init = zero(Complex{BigFloat}))
        tol = BigFloat(2)^(-prec + 20)
        for _ in 1:maxiter                       # Aberth-Ehrlich iteration
            maxcorr = zero(BigFloat)
            for i in 1:n
                ratio = f(z[i]) / df(z[i])
                s = sum((1 / (z[i] - z[j]) for j in 1:n if j != i); init = zero(Complex{BigFloat}))
                w = ratio / (1 - ratio * s)
                z[i] -= w
                maxcorr = max(maxcorr, abs(w))
            end
            maxcorr < tol && break
        end
        z
    end
end

function _cevalq(p::MPoly, T::Symbol, z)
    cs = coefficients(p, T)
    r = zero(z)
    for k in length(cs):-1:1
        r = r * z + BigFloat(constant_value(cs[k]))
    end
    r
end

"""Numerical computation of the isolated points: real points `phi(t)` reached by
non-real parameters `t` (roots of `resultant(h1, h2, s)`)."""
function compute_isolated_points(c::Curve; eps = 1e-10)
    R = resultant(c.h[1], c.h[2], c.S)
    c.IP_lst = Vector{Float64}[]
    (iszero(R) || isconstant(R)) && return c.IP_lst
    setprecision(BigFloat, 256) do
        for (g, _) in squarefree_factorization(UPoly(univariate(R, c.T))), tt in _complex_roots(g)
            abs(imag(tt)) < 1e-30 && continue                # real parameter
            ev = [_cevalq(c.NP[i], c.T, tt) / _cevalq(c.DP[i], c.T, tt) for i in 1:c.n]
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
        coords = Float64.(_phi_at(c, get_midpoint(t)))
        @printf(io, "%s : [ %+10.6f, %+10.6f],   t: %+10.6f   %s\n", str, coords[1], coords[2],
                get_approximation(t), t.other)
    end
end
_pts(c::Curve, L) = [(t, _phi_at(c, get_midpoint(t))) for t in L]

function poles(c::Curve; io::IO = stdout)
    if c.verbose
        println(io, "* Poles:  ")
        foreach(t -> @printf(io, "%s :  t: %+10.6f   %s\n", "", get_approximation(t), t.other), c.Pt)
    end
    c.Pt
end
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
extreme_points(c::Curve; io::IO = stdout) = _printed(c, io, "* Extreme points:", c.Et)
boundary_points(c::Curve; io::IO = stdout) = _printed(c, io, "* Boundary points:", c.Bdt)
cusps(c::Curve; io::IO = stdout) = _printed(c, io, "* Cusps:", c.Ct)
double_points(c::Curve; io::IO = stdout) = _printed(c, io, "* Double points:", c.Dt)
function isolated_points(c::Curve; io::IO = stdout)
    if c.verbose
        println(io, "* Isolated points:")
        foreach(p -> @printf(io, "%s : [ %+10.6f, %+10.6f]    i\n", "", p[1], p[2]), c.IP_lst)
    end
    c.IP_lst
end
function point_summary(c::Curve; io::IO = stdout)
    isolated_points(c; io); point_at_infinity(c; io); poles(c; io); extreme_points(c; io)
    boundary_points(c; io); cusps(c; io); double_points(c; io)
    nothing
end

get_phi(c::Curve) = [(c.NP[i], c.DP[i]) for i in 1:c.n]
get_assoc(c::Curve) = c.h
get_box(c::Curve) = c.box

# ---------------------------------------------------------------------------
# Topology

"""
    topology(c) -> Vector{Vector{RootOf}}

Compute all points and split the sorted parameters at the poles into sequences
`Sq`; consecutive parameters of a sequence bound a topologically trivial arc.
"""
function topology(c::Curve)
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
            Sq[1] = _sortalg(vcat(Sq[1], Sq[end]))
            pop!(Sq)
        end
    end
    c.Sq = Sq
    _log(c, "-- END topology\n")
    Sq
end
topology(p::AbstractVector, q::AbstractVector; kw...) = (c = parametrization(p, q; kw...); topology(c); c)

get_points(L, R, d) = d == 0 ? Any[L, R] : Any[L, compute_rational_in_between(L, R, d)..., R]

"""
    draw(c; NN = 2) -> (points, segments)

The graph of the topology as data (the Maple version returns a plot):
`points` is a list of `(coords, label)` with label "b"/"o" (boundary or sample
point, black), "e" (extreme, khaki), "i" (isolated, red asterisk) or a
combination of "c"/"d" (cusp/double point, red box); `segments` is a list of
coordinate pairs.  Coordinates are `Float64`, computed exactly at the rational
parameters or at the midpoints of the isolating intervals.
"""
function draw(c::Curve; NN::Integer = 2)
    isempty(c.Tt) && topology(c)
    pts = Tuple{Vector{Float64},String}[]
    segs = Tuple{Vector{Float64},Vector{Float64}}[]
    co(t) = Float64.(_phi_at(c, _par(t)))
    seg!(a, b) = push!(segs, (co(a), co(b)))
    pt!(a) = push!(pts, (co(a), _label(a)))
    for L in c.Sq
        for i in 1:length(L)-1
            (L[i].other == "b" && L[i+1].other == "b") && continue
            points = get_points(L[i], L[i+1], NN)
            for j in 1:length(points)-1
                seg!(points[j], points[j+1]); pt!(points[j]); pt!(points[j+1])
            end
        end
        # We might need to connect the first and the last point
        if L[1].other != "b" || L[end].other != "b"
            lst1 = [L[1].J[1] - i for i in 1:NN]
            seg!(L[1], lst1[1])
            foreach(i -> seg!(lst1[i], lst1[i+1]), 1:NN-1)
            foreach(pt!, lst1)
            lst2 = [L[end].J[2] + i for i in 1:NN]
            seg!(L[end], lst2[1])
            foreach(i -> seg!(lst2[i], lst2[i+1]), 1:NN-1)
            foreach(pt!, lst2)
            seg!(lst1[NN], lst2[NN])
        end
    end
    foreach(p -> push!(pts, (p, "i")), c.IP_lst)
    (points = pts, segments = segs)
end
draw(p::AbstractVector, q::AbstractVector; NN::Integer = 3, kw...) = draw(topology(p, q; kw...); NN)

"""
    draw_svg(c, filename; NN = 2, size = 500)

Optional minimal drawing without plotting dependencies: writes the graph of
[`draw`](@ref) as an SVG file (Maple colours), in the bounding box.
"""
function draw_svg(c::Curve, filename::AbstractString; NN::Integer = 2, size::Integer = 500)
    g = draw(c; NN)
    b = c.box
    l, r, bo, to = Float64(b.left), Float64(b.right), Float64(b.bottom), Float64(b.top)
    X(x) = (x - l) / (r - l) * size
    Y(y) = size - (y - bo) / (to - bo) * size
    col(lbl) = lbl in ("b", "o") ? "black" : lbl == "e" ? "khaki" : lbl == "r" ? "blue" : "red"
    open(filename, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$size" height="$size" viewBox="0 0 $size $size">""")
        println(io, """<rect x="0" y="0" width="$size" height="$size" fill="white" stroke="black"/>""")
        for (p, q) in g.segments
            @printf(io, "<line x1=\"%.3f\" y1=\"%.3f\" x2=\"%.3f\" y2=\"%.3f\" stroke=\"green\" stroke-width=\"1.5\"/>\n",
                    X(p[1]), Y(p[2]), X(q[1]), Y(q[2]))
        end
        for (p, lbl) in g.points
            if lbl in ("b", "o", "e", "r")
                @printf(io, "<circle cx=\"%.3f\" cy=\"%.3f\" r=\"3\" fill=\"%s\"/>\n", X(p[1]), Y(p[2]), col(lbl))
            else
                @printf(io, "<rect x=\"%.3f\" y=\"%.3f\" width=\"7\" height=\"7\" fill=\"red\"/>\n", X(p[1]) - 3.5, Y(p[2]) - 3.5)
            end
        end
        println(io, "</svg>")
    end
    filename
end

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

end # module PTOPO
