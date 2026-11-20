# Julia port of SLV (Maple library for real algebraic numbers); original author not recorded in the source files.
# Source: SLV.mpl from https://github.com/zafeirakopoulos/milne and https://github.com/zafeirakopoulos/PTOPO. Ported 2026-11-20.
#
# upoly.jl -- dense univariate helpers over Q: evaluation, gcd, square-free
# factorisation and exact real root isolation (Descartes / bisection).  These replace
# the Maple built-ins `factors` and `RootFinding[Isolate]` used by SLV:-solve_1; they
# are not part of the original Maple code.

const UPoly = Vector{QQ}   # ascending coefficients, trimmed (no trailing zeros)

utrim!(p::UPoly) = (while !isempty(p) && iszero(p[end]); pop!(p); end; p)
udeg(p::UPoly) = length(p) - 1

function to_dense(p::MPoly, v::Symbol)
    vs = vars(p)
    (isempty(vs) || vs == [v]) || error("to_dense: polynomial $p is not univariate in $v")
    utrim!(QQ[constant_value(c) for c in coefficients(p, v)])
end
function to_dense(p::MPoly)
    vs = vars(p)
    isempty(vs) && return utrim!(QQ[constant_value(p)])
    length(vs) == 1 || error("to_dense: polynomial $p is not univariate")
    to_dense(p, vs[1])
end
from_dense(c::UPoly, v::Symbol) = from_coefficients(c, v)

function ueval(p::UPoly, x)
    r = zero(QQ)
    for k in length(p):-1:1
        r = r * x + p[k]
    end
    r
end
usign(p::UPoly, x) = sign(ueval(p, x))

function uderiv(p::UPoly)
    length(p) <= 1 && return QQ[]
    QQ[p[k+1] * k for k in 1:length(p)-1]
end

function udivrem(a::UPoly, b::UPoly)
    isempty(b) && throw(DivideError())
    r = copy(a)
    db = udeg(b)
    q = zeros(QQ, max(length(a) - db, 0))
    while length(r) >= length(b)
        k = length(r) - length(b)
        c = r[end] / b[end]
        q[k+1] = c
        for i in 1:length(b)
            r[k+i] -= c * b[i]
        end
        utrim!(r)
    end
    utrim!(q), r
end

function umonic(p::UPoly)
    isempty(p) && return p
    p ./ p[end]
end

function ugcd(a::UPoly, b::UPoly)
    a, b = utrim!(copy(a)), utrim!(copy(b))
    while !isempty(b)
        a, b = b, udivrem(a, b)[2]
    end
    umonic(a)
end

"""Primitive integer polynomial with positive leading coefficient."""
function uprim(p::UPoly)
    isempty(p) && return p
    l = reduce(lcm, denominator.(p)); g = reduce(gcd, numerator.(p .* l))
    q = p .* (l // g)
    q[end] < 0 ? -q : q
end

"""Yun square-free factorisation: returns [(g_k, k)] with prod g_k^k = p/lc."""
function usqfree(p::UPoly)
    res = Tuple{UPoly,Int}[]
    udeg(p) <= 0 && return res
    a = umonic(p)
    b = uderiv(a)
    c = ugcd(a, b)
    w = udivrem(a, c)[1]
    y = udivrem(b, c)[1]
    dw = uderiv(w)
    z = _usub(y, dw)
    k = 1
    while udeg(w) > 0
        g = ugcd(w, z)
        udeg(g) > 0 && push!(res, (g, k))
        w = udivrem(w, g)[1]
        y = udivrem(z, g)[1]
        z = _usub(y, uderiv(w))
        k += 1
    end
    res
end

function _usub(a::UPoly, b::UPoly)
    n = max(length(a), length(b))
    r = zeros(QQ, n)
    r[1:length(a)] .+= a
    r[1:length(b)] .-= b
    utrim!(r)
end

# Taylor shift p(x + c)
function ushift(p::UPoly, c)
    q = copy(p)
    n = length(q)
    for i in 1:n-1, j in n-1:-1:i
        q[j] += c * q[j+1]
    end
    q
end
uscale(p::UPoly, s) = QQ[p[k] * s^(k - 1) for k in 1:length(p)]

function signvar(v)
    cnt = 0; last = 0
    for c in v
        s = sign(c)
        s == 0 && continue
        last != 0 && s != last && (cnt += 1)
        last = s
    end
    cnt
end

"""Descartes bound on the number of roots of p in the open interval (a, b)."""
function descartes_count(p::UPoly, a, b)
    q = uscale(ushift(p, a), b - a)  # roots in (0,1)
    signvar(ushift(reverse(q), one(QQ)))
end

"""Power of two strictly bigger than the absolute value of every root (Cauchy)."""
function root_bound(p::UPoly)
    lc = abs(p[end])
    m = maximum(abs(c) for c in p[1:end-1]; init = zero(QQ))
    B = 1 + m / lc
    k = 0
    while big(2)^k <= B
        k += 1
    end
    QQ(big(2)^k)
end

function simplest_rational_between(a::QQ, b::QQ)
    # simplest rational in the closed interval [a, b], a <= b (Stern-Brocot)
    a > b && ((a, b) = (b, a))
    if a <= 0 <= b
        return zero(QQ)
    end
    if b < 0
        return -simplest_rational_between(-b, -a)
    end
    fl = floor(a)
    if fl == a
        return QQ(fl)
    end
    if fl + 1 <= b
        return QQ(fl + 1)
    end
    # a and b share integer part
    r = simplest_rational_between(inv(b - fl), inv(a - fl))
    return fl + inv(r)
end

"""
    isolate_real_roots(p) -> (rational_roots, intervals, p_deflated)

Exact isolation of the real roots of a square-free polynomial `p`.  Rational roots
are returned exactly; every other root gets an open isolating interval `(a, b)`
with rational endpoints that are not roots and that contains no rational root;
the intervals isolate the roots of `p_deflated` = p / prod (x - r) over the rational roots r.
"""
function isolate_real_roots(p::UPoly)
    rats = QQ[]
    ints = Tuple{QQ,QQ}[]
    udeg(p) <= 0 && return rats, ints, p
    B = root_bound(p)
    stack = [(-B, B)]
    while !isempty(stack)
        a, b = pop!(stack)
        v = descartes_count(p, a, b)
        if v == 0
            continue
        elseif v == 1
            push!(ints, (a, b))
        else
            m = (a + b) / 2
            if iszero(ueval(p, m))
                # deflate the rational root and start again
                q = udivrem(p, QQ[-m, 1])[1]
                r2, i2, q2 = isolate_real_roots(q)
                return sort!(vcat(rats, [m], r2)), i2, q2
            end
            push!(stack, (m, b))
            push!(stack, (a, m))
        end
    end
    # detect rational roots that sit strictly inside isolating intervals
    pz = uprim(p)
    L = abs(numerator(pz[end]))
    keep = Tuple{QQ,QQ}[]
    for (a, b) in ints
        sa = usign(p, a)
        while (b - a) * L * L >= 1
            m = (a + b) / 2
            sm = usign(p, m)
            if sm == 0
                push!(rats, m); a = b = m; break
            elseif sm == sa
                a = m
            else
                b = m
            end
        end
        a == b && continue
        r = simplest_rational_between(a, b)
        if a < r < b && denominator(r) <= L && iszero(ueval(p, r))
            push!(rats, r)
        else
            push!(keep, (a, b))
        end
    end
    pd = p
    for r in rats
        pd = udivrem(pd, QQ[-r, 1])[1]
    end
    sort!(rats), keep, pd
end
