# Real algebraic numbers in the isolating-interval representation. Part of alcyon.Arithmetic.
# Authors and origin: the SLV port (Julia port of the Maple library SLV; original author not
# recorded in its source files; ported 2026 for alcyon):
#  - src/rootof.jl (this file, moved with git mv): the RootOf data structure (Maple `rootof`
#    module: rootof, refine, get_*, set_var, is_rational, display);
#  - src/SLV.jl: compare, sign_at_1, sign_at_2 and their helpers, is_leq/is_equal/is_geq,
#    is_in_list, compute_rational_in_between, print_list_algnum_1/2, fdisplay_1/2 (moved here in
#    consolidation step 2, 2026; the root-isolation part of SLV.jl, solve_1/solve_2/solve_h_2,
#    is in alcyon.Algebra.Polynomials.RootIsolation).
# Consolidation step 2: the defining polynomial is a UnivariatePolynomial of
# alcyon.Algebra.Polynomials (was SLV's dense `UPoly = Vector{Rational{BigInt}}`), isless is
# defined, and `continued_fraction` / `ContinuedFraction(::RootOf)` (continued_fractions.jl)
# convert to the continued-fraction representation of h sabri's AlgebraicNumber.

using ..Citation: cite       # the papers implemented here, cited inside the functions

"""
    RootOf

A real algebraic number represented by a square-free polynomial with integer
coefficients and an isolating interval `J = [J[1], J[2]]` (Maple `rootof` of SLV).

Fields (as in the Maple module): `XX` (variable), `poly` (the defining polynomial, a
`UnivariatePolynomial` over QQ), `J` (current isolating interval, refined in place), `sJ` (the
first isolating interval, never refined), `mult` (multiplicity in the original polynomial),
`other` (label used by PTOPO), `sgnL` (sign of `poly` at `J[1]`).
If `J[1] == J[2]` the number is rational and equal to `J[1]`.

`RootOf`s are compared with [`compare`](@ref) (or `<`, `isless`; `==` is identity, use
[`is_equal`](@ref)).
"""
mutable struct RootOf
    XX::Symbol
    poly::UnivariatePolynomial{Nemo.QQPolyRingElem,Algebra.QQ}
    J::Vector{Rational{BigInt}}
    sJ::Vector{Rational{BigInt}}
    mult::Int
    other::String
    sgnL::Int
end

# the primitive integer polynomial with positive leading coefficient (SLV `uprim`, here `_uprim`
# until the reorganization by concept) is `normalize(u)` of alcyon.Algebra.Polynomials
# (univariate.jl)
_usign(p::UnivariatePolynomial, x) = Int(sign(evaluate(p, x)))

"""    rootof(poly, interval, multiplicity) -> RootOf
Constructor (Maple `rootof`).  `poly` is a univariate polynomial (or a polynomial plus a
variable)."""
function rootof(poly::AbstractAlcyonPolynomial, interval, multiplicity::Integer = 1)
    vs = vars(poly)
    length(vs) == 1 || error("rootof: needs a univariate polynomial")
    rootof(univariate(poly, vs[1]), vs[1], interval, multiplicity)
end
function rootof(p::UnivariatePolynomial, XX::Symbol, interval, multiplicity::Integer = 1)
    p = normalize(UnivariatePolynomial{Nemo.QQPolyRingElem,Algebra.QQ}(univariate(p, XX)))
    J = Rational{BigInt}[interval[1], interval[2]]
    if degree(p) == 1
        cs = coefficients(p)
        ta = -cs[1] / cs[2]
        J = Rational{BigInt}[ta, ta]
    end
    sgnL = J[1] == J[2] ? 0 : _usign(p, J[1])
    RootOf(XX, p, J, copy(J), multiplicity, "", sgnL)
end
"""    rootof(r::Rational) -- the rational number `r` as a RootOf (of x - r)"""
rootof(r::Union{Integer,Rational}, XX::Symbol = :x) =
    rootof(UnivariatePolynomial{Nemo.QQPolyRingElem,Algebra.QQ}([-Rational{BigInt}(r), 1], XX), XX, (r, r))

"""    get_poly(a::RootOf) -- the defining (square-free, integer) polynomial of `a`, as a `MultivariatePolynomial` in its variable"""
get_poly(a::RootOf) = multivariate(univariate(a.poly, a.XX))
"""    get_multiplicity(a::RootOf) -- the multiplicity of `a` as a root of the polynomial it was isolated from"""
get_multiplicity(a::RootOf) = a.mult
"""    get_degree(a::RootOf) -- the degree of the defining polynomial"""
get_degree(a::RootOf) = degree(a.poly)
"""    get_interval(a::RootOf) -- a copy `[left, right]` of the isolating interval (`left == right` for a rational)"""
get_interval(a::RootOf) = copy(a.J)
"""    get_left(a::RootOf), get_right(a::RootOf) -- the endpoints of the isolating interval"""
get_left(a::RootOf) = a.J[1]
"""    get_right(a::RootOf) -- the right endpoint of the isolating interval"""
get_right(a::RootOf) = a.J[2]
"""    get_midpoint(a::RootOf) -- the midpoint of the isolating interval (exact rational)"""
get_midpoint(a::RootOf) = (a.J[1] + a.J[2]) / 2
"""    get_approximation(a::RootOf) -- the midpoint of the isolating interval as a `Float64`"""
get_approximation(a::RootOf) = Float64(get_midpoint(a))
"""    get_sgn_left(a::RootOf) -- the sign of the defining polynomial at the left endpoint (0 for a rational)"""
get_sgn_left(a::RootOf) = a.sgnL
"""    get_sgn_right(a::RootOf) -- the sign of the defining polynomial at the right endpoint"""
get_sgn_right(a::RootOf) = -a.sgnL
"""Sign of the derivative of the defining polynomial at the root ( = -sign at left endpoint)."""
get_sgn_deriv(a::RootOf) = -a.sgnL
"""    set_var!(a::RootOf, v::Symbol) -- rename the variable of the defining polynomial (in place)"""
set_var!(a::RootOf, v::Symbol) = (a.XX = v; a)
"""    is_rational(a) -- whether the algebraic number is rational (its isolating interval is a point); `true` for integers and rationals"""
is_rational(a::RootOf) = a.J[1] == a.J[2]

"""Bisect the isolating interval once.  (Difference from Maple: if the midpoint is
a root, the number is rational and the interval collapses to that point.)"""
function refine_once!(a::RootOf)
    is_rational(a) && return a
    m = get_midpoint(a)
    fm = _usign(a.poly, m)
    if fm == 0
        a.J = Rational{BigInt}[m, m]
    elseif fm * a.sgnL < 0
        a.J = Rational{BigInt}[a.J[1], m]
    else
        a.J = Rational{BigInt}[m, a.J[2]]
    end
    a
end
"""
    refine!(a::RootOf, nb = 1)
    refine!(a::RootOf; width)

Bisect the isolating interval of `a` (in place, see `refine_once!`): `nb` times, or (with the
keyword `width`, a positive rational or number) until it is no wider than `width`, i.e.
`get_right(a) - get_left(a) <= width` (at once for a rational `a`). Returns `a`; e.g.
`get_midpoint(refine!(a; width = big"1e-30"))` approximates `a` to 1e-30.
"""
function refine!(a::RootOf, nb::Integer = 1; width = nothing)
    if width === nothing
        for _ in 1:nb
            refine_once!(a)
        end
    else
        # reorganization by concept: the loop `while a.J[2] - a.J[1] > w; refine!(a, 10); end`
        # was written out in the tests of Geometry.Curves and RootIsolation (slv.jl)
        width > 0 || throw(ArgumentError("refine!: width must be positive"))
        while a.J[2] - a.J[1] > width
            refine_once!(a)
        end
    end
    a
end
"""    width(a::RootOf) -- the width `get_right(a) - get_left(a)` of the isolating interval (0 for a rational)"""
width(a::RootOf) = a.J[2] - a.J[1]

function display(io::IO, a::RootOf)
    println(io, "< ", get_poly(a), ", [", a.J[1], ", ", a.J[2], "], ",
            round(get_approximation(a); digits = 10), " >  mult=", a.mult)
end
display(a::RootOf) = display(stdout, a)

Base.show(io::IO, a::RootOf) = print(io, "RootOf(", get_poly(a), ", [", a.J[1], ", ", a.J[2], "] ≈ ",
                                       round(get_approximation(a); sigdigits = 10), ")")

"""    copy_rootof(a::RootOf) -- an independent copy (`RootOf` is mutable: refinement changes the interval); also `copy(a)`"""
copy_rootof(a::RootOf) = RootOf(a.XX, copy(a.poly), copy(a.J), copy(a.sJ), a.mult, a.other, a.sgnL)
Base.copy(a::RootOf) = copy_rootof(a)

# ---------------------------------------------------------------------------
# Comparison of (a, b):  a < b  -1,  a > b  1,  a = b  0   (from the SLV port, src/SLV.jl)

compare_rational_rational(a, b) = a < b ? -1 : (a > b ? 1 : 0)

function compare_rootof_rational(alpha::RootOf, q)
    is_rational(alpha) && return compare_rational_rational(get_left(alpha), q)
    # q outside the isolating interval
    q <= alpha.J[1] && return 1
    q >= alpha.J[2] && return -1
    # q is inside J
    sgn_fq = _usign(alpha.poly, q)
    if sgn_fq == 0
        # Maple raises "We should have computed the rational root already".
        # Here the polynomial is square-free with a unique root in J, so alpha = q.
        return 0
    end
    if get_sgn_left(alpha) < 0
        return sgn_fq < 0 ? 1 : -1
    else
        return sgn_fq < 0 ? -1 : 1
    end
end

get_rational(a::Union{Integer,Rational}) = Rational{BigInt}(a)
get_rational(a::RootOf) = get_midpoint(a)
is_rational(a::Union{Integer,Rational}) = true

"""
    compare(alpha, beta) -> -1, 0, 1

Compare two real algebraic numbers (or rationals).  Isolating intervals are
refined in place.
"""
function compare(alpha::Union{RootOf,Integer,Rational}, beta::Union{RootOf,Integer,Rational})
    if is_rational(alpha)
        is_rational(beta) && return compare_rational_rational(get_rational(alpha), get_rational(beta))
        return -compare_rootof_rational(beta, get_rational(alpha))
    end
    is_rational(beta) && return compare_rootof_rational(alpha, get_rational(beta))

    # Both are algebraic numbers.  Refine 2 times.
    refine!(alpha, 2); refine!(beta, 2)
    # (refinement may have exposed a rational number)
    (is_rational(alpha) || is_rational(beta)) && return compare(alpha, beta)

    alpha.J[2] <= beta.J[1] && return -1
    beta.J[2] <= alpha.J[1] && return 1

    # The common interval will be [a, b]
    if alpha.J[1] >= beta.J[1]
        a = alpha.J[1]
        Fbl = _usign(beta.poly, a)
        Fbl * get_sgn_left(beta) <= 0 && return 1
    else
        a = beta.J[1]
        Fal = _usign(alpha.poly, a)
        Fal * get_sgn_left(alpha) <= 0 && return -1
    end
    if alpha.J[2] <= beta.J[2]
        b = alpha.J[2]
        Fbr = _usign(beta.poly, b)
        Fbr * get_sgn_right(beta) <= 0 && return -1
    else
        b = beta.J[2]
        Far = _usign(alpha.poly, b)
        Far * get_sgn_right(alpha) <= 0 && return 1
    end
    a >= b && error("something is very wrong!!!!")

    # update the isolating intervals; both alpha and beta lie in [a, b]
    alpha.J = Rational{BigInt}[a, b]
    beta.J = Rational{BigInt}[a, b]

    g = gcd(alpha.poly, univariate(beta.poly, var(alpha.poly)))
    sL = _usign(g, a); sR = _usign(g, b)
    sL * sR < 0 && return 0

    # They are not equal.  Refine until the intervals separate.
    while true
        refine!(alpha, 2); refine!(beta, 2)
        alpha.J[2] <= beta.J[1] && return -1
        alpha.J[1] >= beta.J[2] && return 1
    end
end

"""    is_leq(alpha, beta), is_equal(alpha, beta), is_geq(alpha, beta) -- exact comparisons of algebraic numbers (and rationals) through [`compare`](@ref)"""
is_leq(alpha, beta) = compare(alpha, beta) <= 0
"""    is_equal(alpha, beta) -- exact equality of two algebraic numbers, `compare(alpha, beta) == 0`"""
is_equal(alpha, beta) = compare(alpha, beta) == 0
"""    is_geq(alpha, beta) -- `compare(alpha, beta) >= 0`"""
is_geq(alpha, beta) = compare(alpha, beta) >= 0
# consolidation step 2: the order of the reals (`<`, sort); `==` stays identity (RootOf is mutable)
Base.isless(a::RootOf, b::RootOf) = compare(a, b) < 0
Base.isless(a::RootOf, b::Union{Integer,Rational}) = compare(a, b) < 0
Base.isless(a::Union{Integer,Rational}, b::RootOf) = compare(a, b) < 0

"""Assumes alpha != beta.  true if alpha <= beta (used for sorting the roots)."""
function compare_by_refinement_only(alpha, beta)
    while true
        _J(alpha)[2] <= _J(beta)[1] && return true
        _J(alpha)[1] >= _J(beta)[2] && return false
        _refine(alpha, 2); _refine(beta, 2)
    end
end
_J(a::RootOf) = a.J
_J(a) = (Rational{BigInt}(a), Rational{BigInt}(a))
_refine(a::RootOf, n) = refine!(a, n)
_refine(a, n) = a

"""
Comparison of pairs of algebraic numbers used by Maple's solve_2 for sorting
(ported as written).  The Julia solve_2 sorts lexicographically with
[`compare`](@ref) instead, because this comparator does not terminate on two
solutions with the same first coordinate.
"""
function compare_by_refinement_only_2(a, b)
    while true
        a[1].J[2] < b[1].J[1] && return true
        a[1].J[1] > b[1].J[2] && return false
        a[2].J[2] > b[2].J[1] && return true
        a[2].J[1] < b[2].J[2] && return false
        refine!(a[1]); refine!(a[2]); refine!(b[1]); refine!(b[2])
    end
end

"""true if the algebraic number alpha is in the list L."""
is_in_list(alpha, L) = any(b -> compare(alpha, b) == 0, L)

# stable merge sort with a user "less than"; never compares an element with itself
function _msort(v::Vector, lt)
    length(v) <= 1 && return copy(v)
    m = length(v) ÷ 2
    a = _msort(v[1:m], lt); b = _msort(v[m+1:end], lt)
    r = similar(v, 0)
    i = j = 1
    while i <= length(a) && j <= length(b)
        if lt(b[j], a[i])
            push!(r, b[j]); j += 1
        else
            push!(r, a[i]); i += 1
        end
    end
    append!(r, a[i:end]); append!(r, b[j:end])
    r
end

# from src/Geometry/Curves/parametric_curves.jl (_sortalg; the PTOPO port of Christina
# Katsamaki's Maple package), moved here in the reorganization by concept: it is about real
# algebraic numbers, not curves
"""
    sort_algebraic(v) -> Vector

The real algebraic numbers `v` (`RootOf`s and rationals, compared with [`compare`](@ref)) in
increasing order. Unlike `sort` (which works through `isless`), it is a stable merge sort
that never compares an element with itself, so equal numbers keep their order (as in the
Maple code of PTOPO) and no isolating interval is refined to compare a number with itself.
"""
sort_algebraic(v) = _msort(v, (a, b) -> compare(a, b) == -1)

# ---------------------------------------------------------------------------
# Sign evaluation (from the SLV port, src/SLV.jl)

"""
    sign_at_1(f, alpha) -> -1, 0, 1

Sign of the univariate polynomial `f` at the real algebraic number `alpha`.
"""
function sign_at_1(f_in, alpha::Union{RootOf,Integer,Rational})
    f_in = MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(f_in)
    iszero(f_in) && return 0
    isconstant(f_in) && return Int(sign(constant_value(f_in)))
    vs = vars(f_in)
    length(vs) == 1 || error("sign_at_1: $f_in is not univariate")
    f = UnivariatePolynomial{Nemo.QQPolyRingElem,Algebra.QQ}(univariate(f_in, vs[1]))
    c = content(f_in)          # positive content (see "The SLV port" in docs/src/Algebra/Polynomials/index.md)
    sign_at_1_internal(f / c, alpha)
end

function sign_at_1_internal(f::UnivariatePolynomial, alpha::Union{RootOf,Integer,Rational})
    alpha isa RootOf || return _usign(f, Rational{BigInt}(alpha))
    is_rational(alpha) && return _usign(f, alpha.J[1])
    g = gcd(f, univariate(alpha.poly, var(f)))
    sL = _usign(g, alpha.J[1]); sR = _usign(g, alpha.J[2])
    sL * sR < 0 && return 0   # alpha is a root of f
    while true   # Maple: "to 100 do"; terminates since f(alpha) != 0
        is_rational(alpha) && return _usign(f, alpha.J[1])
        sgn = sgn_intvl(ieval(f, Interval(alpha.J[1], alpha.J[2])))
        sgn != -2 && return sgn
        refine!(alpha, 100)
    end
end

"""
    sign_at_2(f, alpha, beta, XX = :x, YY = :y) -> -1, 0, 1

Sign of the bivariate polynomial `f(XX, YY)` at the point `(alpha, beta)` of real
algebraic numbers.
"""
function sign_at_2(f_in, alpha::Union{RootOf,Integer,Rational}, beta::Union{RootOf,Integer,Rational}, XX::Symbol = :x, YY::Symbol = :y)
    cite("DBLP:journals/jsc/DiochnosET09")   # the sign of a bivariate polynomial at real algebraic numbers
    f = MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(f_in)
    vs = vars(f)
    isempty(vs) && return Int(sign(constant_value(f)))  # Maple raises an error here
    if length(vs) == 1
        vs[1] == XX && return sign_at_1(f, alpha)
        vs[1] == YY && return sign_at_1(f, beta)
        error("We assume that the bivariate polynomials are in Z[$XX, $YY]")
    end
    (length(vs) >= 3 || !(XX in vs && YY in vs)) && error("We need a bivariate polynomial in Z[$XX, $YY]")

    if is_rational(alpha)
        is_rational(beta) && return Int(sign(evaluate(f, XX => get_left_q(alpha), YY => get_left_q(beta))))
        return sign_at_1(numer(subs(f, XX => get_left_q(alpha))), beta)
    end
    is_rational(beta) && return sign_at_1(numer(subs(f, YY => get_left_q(beta))), alpha)

    # First check with interval arithmetic (twice, as in Maple)
    for _ in 1:2
        r = _isign2(f, alpha, beta, XX, YY)
        r != -2 && return r
        refine!(alpha, 100); refine!(beta, 100)
        (is_rational(alpha) || is_rational(beta)) && return sign_at_2(f, alpha, beta, XX, YY)
    end
    # Exact zero test (replaces the subresultant / Cauchy-index evaluation of
    # the Maple code, see "The SLV port" in docs/src/Algebra/Polynomials/index.md), then refine until the sign is certified.
    _is_zero_at_2(f, alpha, beta, XX, YY) && return 0
    while true
        r = _isign2(f, alpha, beta, XX, YY)
        r != -2 && return r
        refine!(alpha, 100); refine!(beta, 100)
        (is_rational(alpha) || is_rational(beta)) && return sign_at_2(f, alpha, beta, XX, YY)
    end
end
get_left_q(a::RootOf) = a.J[1]
get_left_q(a) = Rational{BigInt}(a)

_isign2(f, alpha, beta, XX, YY) =
    sgn_intvl(ieval(f, Dict(XX => Interval(alpha.J[1], alpha.J[2]), YY => Interval(beta.J[1], beta.J[2]))))

# f(alpha, beta) == 0 ?  alpha, beta irrational RootOfs.
function _is_zero_at_2(f::MultivariatePolynomial, alpha::RootOf, beta::RootOf, XX::Symbol, YY::Symbol)
    P = multivariate(univariate(alpha.poly, XX))
    fr = rem_exact(f, P, XX)        # f(alpha, y) = fr(alpha, y), deg_XX fr < deg P
    iszero(fr) && return true
    cs = coefficients(fr, XX)
    qd = findlast(c -> sign_at_1(c, beta) != 0, cs)
    qd === nothing && return true   # f(x, beta) == 0 mod P
    qd -= 1
    qd == 0 && return false         # f(alpha, beta) = c0(beta) != 0
    F = from_coefficients(cs[1:qd+1], XX)
    # gcd(P, F(., beta)) is the first subresultant whose principal coefficient
    # does not vanish at beta.
    G = F
    for k in 0:qd-1
        Sk = subresultant(P, F, k, XX)
        if sign_at_1(coeff(Sk, XX, k), beta) != 0
            k == 0 && return false   # resultant != 0: no common root
            G = Sk
            break
        end
    end
    # G(., beta) divides P; alpha is its root iff it changes sign on alpha's interval
    s1 = sign_at_1(subs(G, XX => alpha.J[1]), beta)
    s2 = sign_at_1(subs(G, XX => alpha.J[2]), beta)
    s1 * s2 < 0
end

"""
    compute_rational_in_between(alpha, beta, nb = 1) -> Vector{Rational{BigInt}}

`2^nb` rational numbers strictly between `alpha` and `beta` (which must differ).
(From the SLV port, src/SLV.jl.)
"""
function compute_rational_in_between(alpha, beta, nb::Integer = 1)
    if is_equal(alpha, beta)
        @warn "This should never happen. Compute a rational between two equal numbers!"
        return [get_rational(alpha)]
    end
    N = 2^nb
    if !(alpha isa RootOf)
        alpha = Rational{BigInt}(alpha)
        if !(beta isa RootOf)
            beta = Rational{BigInt}(beta)
            if compare(alpha, beta) <= 0
                h = (beta - alpha) / (N + 1); return [alpha + h * k for k in 1:N]
            else
                h = (alpha - beta) / (N + 1); return [beta + h * k for k in 1:N]
            end
        else
            if compare(alpha, beta) <= 0
                h = (beta.J[1] - alpha) / (N + 1); return [alpha + h * k for k in 1:N]
            else
                h = (alpha - beta.J[2]) / (N + 1); return [beta.J[2] + h * k for k in 1:N]
            end
        end
    else
        if !(beta isa RootOf)
            beta = Rational{BigInt}(beta)
            if compare(alpha, beta) <= 0
                h = (beta - alpha.J[2]) / (N + 1); return [alpha.J[2] + h * k for k in 1:N]
            else
                h = (alpha.J[1] - beta) / (N + 1); return [beta + h * k for k in 1:N]
            end
        else
            if compare_by_refinement_only(alpha, beta)
                h = (beta.J[1] - alpha.J[2]) / N; return [alpha.J[2] + h * k for k in 1:N]
            else
                h = (alpha.J[1] - beta.J[2]) / N; return [beta.J[2] + h * k for k in 1:N]
            end
        end
    end
end

# ---------------------------------------------------------------------------
# Printing (from the SLV port, src/SLV.jl)

"""    print_list_algnum_1(L; io = stdout) -- print a list of algebraic numbers (one `display` line each: polynomial, interval, approximation, multiplicity)"""
print_list_algnum_1(L; io::IO = stdout) = (foreach(a -> display(io, a), L); nothing)
"""    print_list_algnum_2(L; io = stdout) -- print a list of pairs of algebraic numbers (the solutions of a bivariate system)"""
function print_list_algnum_2(L; io::IO = stdout)
    for p in L
        display(io, p[1]); display(io, p[2]); println(io)
    end
end
_approx(a::RootOf) = get_approximation(a)
_approx(a) = Float64(a)
"""    fdisplay_1(L; io = stdout) -- print the floating-point approximations of a list of algebraic numbers"""
fdisplay_1(L; io::IO = stdout) = foreach(s -> @printf(io, "[ %+5.10f ] \n", _approx(s)), L)
"""    fdisplay_2(L; io = stdout) -- print the floating-point approximations of a list of pairs (points of the plane)"""
fdisplay_2(L; io::IO = stdout) = foreach(s -> @printf(io, "[ %+5.10f, %+5.10f ] \n", _approx(s[1]), _approx(s[2])), L)
