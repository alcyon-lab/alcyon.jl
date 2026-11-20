# Julia port of SLV (Maple library for real algebraic numbers); original author not recorded in the source files.
# Source: SLV.mpl, rootof.mpl, subres.mpl, INTERVALs.mpl, IntervalPow.mpl from
# https://github.com/zafeirakopoulos/milne (SLV/) and https://github.com/zafeirakopoulos/PTOPO
# (the newer PTOPO copy, 2021-2024, is the base; the union of both copies is ported). Ported 2026-11-20.

"""
    SLV

Real algebraic numbers and exact real solving of univariate polynomials and
bivariate polynomial systems.  Julia port of the Maple library SLV.

Polynomials are [`MPoly`](@ref) values over `Rational{BigInt}`; create variables with
`polyvar(:x)`.  Real algebraic numbers are [`RootOf`](@ref) values (square-free
integer polynomial + isolating interval); rational numbers may be used wherever a
real algebraic number is accepted.
"""
module SLV

using Printf

export QQ, MPoly, polyvar, polyvars, vars, degree, coeff, coefficients, lcoeff, subs, evaluate,
       derivative, resultant, prem, divide_exact, numer, isconstant, constant_value
export Interval, sgn_intvl
export RootOf, rootof, get_poly, get_multiplicity, get_degree, get_approximation, get_interval,
       get_left, get_right, get_midpoint, get_sgn_left, get_sgn_right, get_sgn_deriv, set_var!,
       is_rational, refine_once!, refine!
export PRS
export sign_at_1, sign_at_2, is_leq, is_equal, is_geq, compare, is_in_list, solve_1, solve_2,
       solve_h_2, compute_rational_in_between, print_list_algnum_1, print_list_algnum_2,
       fdisplay_1, fdisplay_2

include("poly.jl")
include("upoly.jl")
include("intervals.jl")
include("rootof.jl")
include("subres.jl")

const AlgNum = Union{RootOf,Integer,Rational}

# ---------------------------------------------------------------------------
# Comparison of (a, b):  a < b  -1,  a > b  1,  a = b  0

compare_rational_rational(a, b) = a < b ? -1 : (a > b ? 1 : 0)

function compare_rootof_rational(alpha::RootOf, q)
    is_rational(alpha) && return compare_rational_rational(get_left(alpha), q)
    # q outside the isolating interval
    q <= alpha.J[1] && return 1
    q >= alpha.J[2] && return -1
    # q is inside J
    sgn_fq = usign(alpha.poly, q)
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

get_rational(a::Union{Integer,Rational}) = QQ(a)
get_rational(a::RootOf) = get_midpoint(a)
is_rational(a::Union{Integer,Rational}) = true

"""
    compare(alpha, beta) -> -1, 0, 1

Compare two real algebraic numbers (or rationals).  Isolating intervals are
refined in place.
"""
function compare(alpha::AlgNum, beta::AlgNum)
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
        Fbl = usign(beta.poly, a)
        Fbl * get_sgn_left(beta) <= 0 && return 1
    else
        a = beta.J[1]
        Fal = usign(alpha.poly, a)
        Fal * get_sgn_left(alpha) <= 0 && return -1
    end
    if alpha.J[2] <= beta.J[2]
        b = alpha.J[2]
        Fbr = usign(beta.poly, b)
        Fbr * get_sgn_right(beta) <= 0 && return -1
    else
        b = beta.J[2]
        Far = usign(alpha.poly, b)
        Far * get_sgn_right(alpha) <= 0 && return 1
    end
    a >= b && error("something is very wrong!!!!")

    # update the isolating intervals; both alpha and beta lie in [a, b]
    alpha.J = QQ[a, b]
    beta.J = QQ[a, b]

    g = ugcd(alpha.poly, beta.poly)
    sL = usign(g, a); sR = usign(g, b)
    sL * sR < 0 && return 0

    # They are not equal.  Refine until the intervals separate.
    while true
        refine!(alpha, 2); refine!(beta, 2)
        alpha.J[2] <= beta.J[1] && return -1
        alpha.J[1] >= beta.J[2] && return 1
    end
end

is_leq(alpha, beta) = compare(alpha, beta) <= 0
is_equal(alpha, beta) = compare(alpha, beta) == 0
is_geq(alpha, beta) = compare(alpha, beta) >= 0

"""Assumes alpha != beta.  true if alpha <= beta (used for sorting the roots)."""
function compare_by_refinement_only(alpha, beta)
    while true
        _J(alpha)[2] <= _J(beta)[1] && return true
        _J(alpha)[1] >= _J(beta)[2] && return false
        _refine(alpha, 2); _refine(beta, 2)
    end
end
_J(a::RootOf) = a.J
_J(a) = (QQ(a), QQ(a))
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

# ---------------------------------------------------------------------------
# Sign evaluation

"""
    sign_at_1(f, alpha) -> -1, 0, 1

Sign of the univariate polynomial `f` at the real algebraic number `alpha`.
"""
function sign_at_1(f_in, alpha::AlgNum)
    f_in = MPoly(f_in)
    iszero(f_in) && return 0
    isconstant(f_in) && return Int(sign(constant_value(f_in)))
    vs = vars(f_in)
    length(vs) == 1 || error("sign_at_1: $f_in is not univariate")
    f = to_dense(f_in, vs[1])
    c = rcontent(f_in)          # positive content (see README)
    sign_at_1_internal(f ./ c, alpha)
end

function sign_at_1_internal(f::UPoly, alpha::AlgNum)
    alpha isa RootOf || return Int(usign(f, QQ(alpha)))
    is_rational(alpha) && return Int(usign(f, alpha.J[1]))
    g = ugcd(f, alpha.poly)
    sL = usign(g, alpha.J[1]); sR = usign(g, alpha.J[2])
    sL * sR < 0 && return 0   # alpha is a root of f
    while true   # Maple: "to 100 do"; terminates since f(alpha) != 0
        is_rational(alpha) && return Int(usign(f, alpha.J[1]))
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
function sign_at_2(f_in, alpha::AlgNum, beta::AlgNum, XX::Symbol = :x, YY::Symbol = :y)
    f = MPoly(f_in)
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
    # the Maple code, see README), then refine until the sign is certified.
    _is_zero_at_2(f, alpha, beta, XX, YY) && return 0
    while true
        r = _isign2(f, alpha, beta, XX, YY)
        r != -2 && return r
        refine!(alpha, 100); refine!(beta, 100)
        (is_rational(alpha) || is_rational(beta)) && return sign_at_2(f, alpha, beta, XX, YY)
    end
end
get_left_q(a::RootOf) = a.J[1]
get_left_q(a) = QQ(a)

_isign2(f, alpha, beta, XX, YY) =
    sgn_intvl(ieval(f, Dict(XX => Interval(alpha.J[1], alpha.J[2]), YY => Interval(beta.J[1], beta.J[2]))))

# f(alpha, beta) == 0 ?  alpha, beta irrational RootOfs.
function _is_zero_at_2(f::MPoly, alpha::RootOf, beta::RootOf, XX::Symbol, YY::Symbol)
    P = from_dense(alpha.poly, XX)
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

# ---------------------------------------------------------------------------
# Solving

"""
    solve_1(F) -> Vector{RootOf}

Real roots of the univariate polynomial `F` (with multiplicities stored in the
`mult` field), sorted increasingly.
"""
function solve_1(F)
    F = MPoly(F)
    vs = vars(F)
    length(vs) > 1 && error("Not univariate polynomial")
    isempty(vs) && return RootOf[]
    XX = vs[1]
    f = uprim(to_dense(F, XX))        # positive leading coefficient, integer coefficients
    sol = RootOf[]
    for (g, m) in usqfree(f)
        rats, ints, gd = isolate_real_roots(g)
        for r in rats
            push!(sol, rootof(QQ[-r, 1], XX, (r, r), m))
        end
        for I in ints
            push!(sol, rootof(gd, XX, I, m))
        end
    end
    return _msort(sol, compare_by_refinement_only)
end

"""
    solve_2(F, XX = :x, YY = :y) -> Vector{Vector{RootOf}}

Real solutions `[alpha, beta]` of the bivariate system `F = [f1, f2]`, sorted
lexicographically.  The system must have finitely many complex solutions.
"""
function solve_2(F::AbstractVector, XX::Symbol = :x, YY::Symbol = :y)
    f1, f2 = MPoly(F[1]), MPoly(F[2])
    Rx = resultant(f1, f2, YY)
    Ry = resultant(f1, f2, XX)
    (iszero(Rx) || iszero(Ry)) && error("solve_2: the system is not zero-dimensional")
    xs = solve_1(Rx)
    ys = solve_1(Ry)
    Lab = Vector{RootOf}[]
    for a in xs, b in ys
        if sign_at_2(f1, a, b, XX, YY) == 0 && sign_at_2(f2, a, b, XX, YY) == 0
            push!(Lab, [copy_rootof(a), copy_rootof(b)])
        end
    end
    _msort(Lab, (p, q) -> (c = compare(p[1], q[1]); c < 0 || (c == 0 && compare(p[2], q[2]) < 0)))
end

"""
    solve_h_2(h, SS = :s, TT = :t) -> (pairs, Tsol)

Real solving of the symmetric system of "associated polynomials" `h = [h1, h2]`
in `(s, t)` (needed by PTOPO).  Returns `Tsol`, the real roots of
`resultant(h1, h2, SS)`, and the list of index pairs `[i, j]` such that
`(t, s) = (Tsol[i], Tsol[j])` is a real solution.
"""
function solve_h_2(h::AbstractVector, SS::Symbol = :s, TT::Symbol = :t)
    TSsols = solve_2(h, TT, SS)
    Rt = resultant(MPoly(h[1]), MPoly(h[2]), SS)
    Tsol = solve_1(Rt)
    p = Vector{Int}[]
    for (i, tt) in enumerate(Tsol)
        for j in eachindex(TSsols)
            compare(TSsols[j][1], tt) == 0 || continue
            Ssol = TSsols[j][2]; set_var!(Ssol, TT)
            jy = findfirst(r -> compare(r, Ssol) == 0, Tsol)
            jy === nothing && continue
            push!(p, [i, jy])
        end
    end
    return p, Tsol
end

"""
    compute_rational_in_between(alpha, beta, nb = 1) -> Vector{Rational{BigInt}}

`2^nb` rational numbers strictly between `alpha` and `beta` (which must differ).
"""
function compute_rational_in_between(alpha, beta, nb::Integer = 1)
    if is_equal(alpha, beta)
        @warn "This should never happen. Compute a rational between two equal numbers!"
        return [get_rational(alpha)]
    end
    N = 2^nb
    if !(alpha isa RootOf)
        alpha = QQ(alpha)
        if !(beta isa RootOf)
            beta = QQ(beta)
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
            beta = QQ(beta)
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
# Printing

print_list_algnum_1(L; io::IO = stdout) = (foreach(a -> display(io, a), L); nothing)
function print_list_algnum_2(L; io::IO = stdout)
    for p in L
        display(io, p[1]); display(io, p[2]); println(io)
    end
end
_approx(a::RootOf) = get_approximation(a)
_approx(a) = Float64(a)
fdisplay_1(L; io::IO = stdout) = foreach(s -> @printf(io, "[ %+5.10f ] \n", _approx(s)), L)
fdisplay_2(L; io::IO = stdout) = foreach(s -> @printf(io, "[ %+5.10f, %+5.10f ] \n", _approx(s[1]), _approx(s[2])), L)

end # module SLV
