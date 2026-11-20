# Julia port of SLV (Maple library for real algebraic numbers); original author not recorded in the source files.
# Source: SLV.mpl / subres.mpl from https://github.com/zafeirakopoulos/milne and https://github.com/zafeirakopoulos/PTOPO. Ported 2026-11-20.
#
# poly.jl -- minimal exact multivariate polynomial arithmetic over Q (Rational{BigInt}).
# This replaces the Maple kernel operations that SLV relies on (expand, subs, degree,
# coeff, lcoeff, prem, rem, divide, resultant, gcd, content, ...).  It is not part of
# the original Maple code.

const QQ = Rational{BigInt}

# Global registry of variable names.  Exponent vectors index into this registry
# (trailing zeros are trimmed so that polynomials created at different times are
# always compatible).
const _VARS = Symbol[]
const _VARIDX = Dict{Symbol,Int}()

function _varindex(s::Symbol)
    get!(_VARIDX, s) do
        push!(_VARS, s)
        length(_VARS)
    end
end

"""
    MPoly

Sparse multivariate polynomial with `Rational{BigInt}` coefficients.  Variables are
Julia `Symbol`s; create them with [`polyvar`](@ref).
"""
struct MPoly
    terms::Dict{Vector{Int},QQ}
end

_trim(e::Vector{Int}) = (k = findlast(!iszero, e); k === nothing ? Int[] : e[1:k])

function _addterm!(d::Dict{Vector{Int},QQ}, e::Vector{Int}, c)
    iszero(c) && return d
    v = get(d, e, zero(QQ)) + c
    if iszero(v)
        delete!(d, e)
    else
        d[e] = v
    end
    d
end

MPoly() = MPoly(Dict{Vector{Int},QQ}())
MPoly(c::Number) = iszero(c) ? MPoly() : MPoly(Dict(Int[] => QQ(c)))
MPoly(p::MPoly) = p

"""    polyvar(s::Symbol) -> MPoly
The polynomial consisting of the single variable `s`."""
function polyvar(s::Symbol)
    i = _varindex(s)
    e = zeros(Int, i); e[i] = 1
    MPoly(Dict(e => one(QQ)))
end
polyvars(ss::Symbol...) = map(polyvar, ss)

Base.zero(::Type{MPoly}) = MPoly()
Base.one(::Type{MPoly}) = MPoly(1)
Base.zero(::MPoly) = MPoly()
Base.one(::MPoly) = MPoly(1)
Base.iszero(p::MPoly) = isempty(p.terms)
Base.copy(p::MPoly) = MPoly(copy(p.terms))
Base.hash(p::MPoly, h::UInt) = hash(p.terms, h)
Base.:(==)(a::MPoly, b::MPoly) = a.terms == b.terms
Base.:(==)(a::MPoly, b::Number) = a == MPoly(b)
Base.:(==)(a::Number, b::MPoly) = MPoly(a) == b
Base.convert(::Type{MPoly}, c::Number) = MPoly(c)
Base.promote_rule(::Type{MPoly}, ::Type{<:Number}) = MPoly
Base.broadcastable(p::MPoly) = Ref(p)

isconstant(p::MPoly) = all(isempty, keys(p.terms))
isconstant(::Number) = true
"""Value of a constant polynomial."""
constant_value(p::MPoly) = (isconstant(p) || error("polynomial is not constant"); get(p.terms, Int[], zero(QQ)))
constant_value(c::Number) = QQ(c)

function Base.:+(a::MPoly, b::MPoly)
    d = copy(a.terms)
    for (e, c) in b.terms
        _addterm!(d, e, c)
    end
    MPoly(d)
end
Base.:-(a::MPoly) = MPoly(Dict(e => -c for (e, c) in a.terms))
Base.:-(a::MPoly, b::MPoly) = a + (-b)

function _addexp(a::Vector{Int}, b::Vector{Int})
    la, lb = length(a), length(b)
    la < lb && return _addexp(b, a)
    r = copy(a)
    @inbounds for i in 1:lb
        r[i] += b[i]
    end
    r
end

function Base.:*(a::MPoly, b::MPoly)
    (iszero(a) || iszero(b)) && return MPoly()
    d = Dict{Vector{Int},QQ}()
    for (ea, ca) in a.terms, (eb, cb) in b.terms
        _addterm!(d, _addexp(ea, eb), ca * cb)
    end
    MPoly(d)
end
function _scale(a::MPoly, c)
    iszero(c) && return MPoly()
    MPoly(Dict(e => v * c for (e, v) in a.terms))
end
Base.:*(a::MPoly, c::Number) = _scale(a, QQ(c))
Base.:*(c::Number, a::MPoly) = _scale(a, QQ(c))
Base.:+(a::MPoly, c::Number) = a + MPoly(c)
Base.:+(c::Number, a::MPoly) = a + MPoly(c)
Base.:-(a::MPoly, c::Number) = a - MPoly(c)
Base.:-(c::Number, a::MPoly) = MPoly(c) - a
Base.:/(a::MPoly, c::Number) = _scale(a, inv(QQ(c)))
Base.://(a::MPoly, c::Number) = _scale(a, inv(QQ(c)))

function Base.:^(a::MPoly, n::Integer)
    n < 0 && error("negative power of a polynomial")
    r = MPoly(1)
    b = a
    while n > 0
        isodd(n) && (r = r * b)
        n >>= 1
        n > 0 && (b = b * b)
    end
    r
end

"""    vars(p) -> Vector{Symbol}
The variables occurring in `p` (Maple's `indets`), in registry order."""
function vars(p::MPoly)
    used = falses(length(_VARS))
    for e in keys(p.terms), (i, k) in enumerate(e)
        k > 0 && (used[i] = true)
    end
    [_VARS[i] for i in eachindex(used) if used[i]]
end
vars(::Number) = Symbol[]

_exp(e::Vector{Int}, i::Int) = i <= length(e) ? e[i] : 0

"""    degree(p, v::Symbol)
Degree of `p` in `v` (-1 for the zero polynomial)."""
function degree(p::MPoly, v::Symbol)
    iszero(p) && return -1
    i = _varindex(v)
    maximum(_exp(e, i) for e in keys(p.terms))
end
"""    degree(p)  -- total degree (Maple `degree(p)`)"""
degree(p::MPoly) = iszero(p) ? -1 : maximum(sum(e; init = 0) for e in keys(p.terms))
degree(c::Number, args...) = iszero(c) ? -1 : 0

function ldegree(p::MPoly, v::Symbol)
    iszero(p) && return 0
    i = _varindex(v)
    minimum(_exp(e, i) for e in keys(p.terms))
end

"""    coeff(p, v, k) -> MPoly
Coefficient of `v^k` in `p`."""
function coeff(p::MPoly, v::Symbol, k::Integer)
    i = _varindex(v)
    d = Dict{Vector{Int},QQ}()
    for (e, c) in p.terms
        if _exp(e, i) == k
            e2 = copy(e)
            i <= length(e2) && (e2[i] = 0)
            d[_trim(e2)] = c
        end
    end
    MPoly(d)
end

"""    coefficients(p, v) -> Vector{MPoly}  (ascending, index k+1 is coefficient of v^k)"""
function coefficients(p::MPoly, v::Symbol)
    n = degree(p, v)
    n < 0 && return MPoly[]
    i = _varindex(v)
    cs = [MPoly() for _ in 0:n]
    for (e, c) in p.terms
        k = _exp(e, i)
        e2 = copy(e)
        i <= length(e2) && (e2[i] = 0)
        _addterm!(cs[k+1].terms, _trim(e2), c)
    end
    cs
end

function from_coefficients(cs::AbstractVector, v::Symbol)
    x = polyvar(v)
    r = MPoly()
    xp = MPoly(1)
    for c in cs
        r = r + MPoly(c) * xp
        xp = xp * x
    end
    r
end

lcoeff(p::MPoly, v::Symbol) = coeff(p, v, degree(p, v))
lcoeff(c::Number, args...) = QQ(c)

"""Leading coefficient of a univariate (or constant) polynomial."""
function lcoeff(p::MPoly)
    vs = vars(p)
    isempty(vs) && return constant_value(p)
    length(vs) == 1 || error("lcoeff(p) needs a univariate polynomial")
    constant_value(lcoeff(p, vs[1]))
end

"""    subs(p, v => val, ...)
Substitute numbers or polynomials for variables."""
function subs(p::MPoly, prs::Pair{Symbol}...)
    r = p
    for pr in prs
        r = _subs1(r, pr.first, pr.second)
    end
    r
end
subs(c::Number, prs::Pair{Symbol}...) = MPoly(c)

function _subs1(p::MPoly, v::Symbol, val)
    i = _varindex(v)
    any(e -> _exp(e, i) > 0, keys(p.terms)) || return p
    cs = coefficients(p, v)
    # Horner
    r = MPoly()
    valp = MPoly(val)
    for k in length(cs):-1:1
        r = r * valp + cs[k]
    end
    r
end

"""Evaluate a polynomial whose variables are all assigned (returns Rational{BigInt})."""
function evaluate(p::MPoly, prs::Pair{Symbol}...)
    constant_value(subs(p, prs...))
end

function derivative(p::MPoly, v::Symbol)
    i = _varindex(v)
    d = Dict{Vector{Int},QQ}()
    for (e, c) in p.terms
        k = _exp(e, i)
        k == 0 && continue
        e2 = copy(e); e2[i] -= 1
        _addterm!(d, _trim(e2), c * k)
    end
    MPoly(d)
end

# lex comparison of trimmed exponent vectors
function _lexless(a::Vector{Int}, b::Vector{Int})
    n = max(length(a), length(b))
    for i in 1:n
        x, y = _exp(a, i), _exp(b, i)
        x != y && return x < y
    end
    false
end

function _leadterm(p::MPoly)
    best = nothing
    for e in keys(p.terms)
        if best === nothing || _lexless(best, e)
            best = e
        end
    end
    best
end

function _expdiv(a::Vector{Int}, b::Vector{Int})
    n = max(length(a), length(b))
    r = zeros(Int, n)
    for i in 1:n
        r[i] = _exp(a, i) - _exp(b, i)
        r[i] < 0 && return nothing
    end
    _trim(r)
end

"""    divide_exact(a, b) -> MPoly
Exact division a/b in Q[vars]; errors if b does not divide a (Maple `divide`)."""
function divide_exact(a::MPoly, b::MPoly)
    iszero(b) && throw(DivideError())
    if isconstant(b)
        return a / constant_value(b)
    end
    q = Dict{Vector{Int},QQ}()
    r = copy(a.terms)
    eb = _leadterm(b)
    cb = b.terms[eb]
    while !isempty(r)
        er = _leadterm(MPoly(r))
        em = _expdiv(er, eb)
        em === nothing && error("divide_exact: division is not exact")
        cm = r[er] / cb
        q[em] = cm
        for (e, c) in b.terms
            _addterm!(r, _addexp(e, em), -c * cm)
        end
    end
    MPoly(q)
end
divides(a::MPoly, b::MPoly) = try
    divide_exact(a, b); true
catch
    false
end

"""    prem(a, b, v) -> (r, m, q)
Maple's pseudo-remainder: m*a = q*b + r with m = lcoeff(b,v)^(deg(a)-deg(b)+1)."""
function prem(a::MPoly, b::MPoly, v::Symbol)
    da, db = degree(a, v), degree(b, v)
    db < 0 && throw(DivideError())
    if da < db
        return a, MPoly(1), MPoly()
    end
    lb = lcoeff(b, v)
    x = polyvar(v)
    r = a
    q = MPoly()
    for k in da:-1:db
        c = coeff(r, v, k)
        iszero(c) && (r = r * lb; q = q * lb; continue)
        t = c * x^(k - db)
        r = r * lb - t * b
        q = q * lb + t
    end
    r, lb^(da - db + 1), q
end

"""    rem_exact(a, b, v)
Remainder of `a` by `b` in `v` when all leading-coefficient divisions are exact
(Maple `rem` for the cases used in StHa)."""
function rem_exact(a::MPoly, b::MPoly, v::Symbol)
    db = degree(b, v)
    lb = lcoeff(b, v)
    x = polyvar(v)
    r = a
    while degree(r, v) >= db && !iszero(r)
        k = degree(r, v)
        t = divide_exact(lcoeff(r, v), lb) * x^(k - db)
        r = r - t * b
    end
    r
end

# ---------------------------------------------------------------------------
# Determinants (Bareiss, fraction free) and resultants

function bareiss_det(M::Matrix{MPoly})
    n = size(M, 1)
    n == 0 && return MPoly(1)
    A = copy(M)
    sgn = 1
    prev = MPoly(1)
    for k in 1:n-1
        if iszero(A[k, k])
            piv = findfirst(i -> !iszero(A[i, k]), k+1:n)
            piv === nothing && return MPoly()
            piv += k
            A[k, :], A[piv, :] = A[piv, :], A[k, :]
            sgn = -sgn
        end
        for i in k+1:n, j in k+1:n
            A[i, j] = divide_exact(A[k, k] * A[i, j] - A[i, k] * A[k, j], prev)
        end
        prev = A[k, k]
    end
    sgn == 1 ? A[n, n] : -A[n, n]
end

"""    sylvester_matrix(a, b, v)"""
function sylvester_matrix(a::MPoly, b::MPoly, v::Symbol)
    m, n = degree(a, v), degree(b, v)
    ca, cb = coefficients(a, v), coefficients(b, v)
    N = m + n
    S = [MPoly() for _ in 1:N, _ in 1:N]
    for i in 1:n, k in 0:m
        S[i, i+m-k] = ca[k+1]
    end
    for i in 1:m, k in 0:n
        S[n+i, i+n-k] = cb[k+1]
    end
    S
end

"""    resultant(a, b, v)
Sylvester resultant of `a` and `b` with respect to `v` (same convention as Maple)."""
function resultant(a::MPoly, b::MPoly, v::Symbol)
    (iszero(a) || iszero(b)) && return MPoly()
    m, n = degree(a, v), degree(b, v)
    m == 0 && return a^n
    n == 0 && return b^m
    bareiss_det(sylvester_matrix(a, b, v))
end

"""    subresultant(P, F, k, v) -> MPoly
The k-th (determinantal) subresultant polynomial of P and F with respect to v,
for k < min(deg P, deg F)."""
function subresultant(P::MPoly, F::MPoly, k::Int, v::Symbol)
    p, q = degree(P, v), degree(F, v)
    cp, cf = coefficients(P, v), coefficients(F, v)
    nrows = p + q - 2k
    ncols = p + q - k
    rows = Vector{Vector{MPoly}}()
    # x^{q-k-1}P ... P, x^{p-k-1}F ... F ; column c corresponds to x^{ncols-c}
    for sh in q-k-1:-1:0
        row = [MPoly() for _ in 1:ncols]
        for i in 0:p
            row[ncols-(i+sh)] = cp[i+1]
        end
        push!(rows, row)
    end
    for sh in p-k-1:-1:0
        row = [MPoly() for _ in 1:ncols]
        for i in 0:q
            row[ncols-(i+sh)] = cf[i+1]
        end
        push!(rows, row)
    end
    M = [rows[r][c] for r in 1:nrows, c in 1:ncols]
    x = polyvar(v)
    S = MPoly()
    for i in 0:k
        cols = vcat(collect(1:nrows-1), ncols - i)
        S = S + bareiss_det(M[:, cols]) * x^i
    end
    S
end

# ---------------------------------------------------------------------------
# content / primitive part / numer for polynomials

"""Positive rational content of a polynomial (gcd of numerators / lcm of denominators)."""
function rcontent(p::MPoly)
    iszero(p) && return zero(QQ)
    g = zero(BigInt); l = one(BigInt)
    for c in values(p.terms)
        g = gcd(g, numerator(c)); l = lcm(l, denominator(c))
    end
    g // l
end

"""    numer(p) -> MPoly with integer coefficients, positive multiple of p (Maple `numer`)."""
function numer(p::MPoly)
    iszero(p) && return p
    l = one(BigInt)
    for c in values(p.terms)
        l = lcm(l, denominator(c))
    end
    p * l
end

"""Primitive integer polynomial: p divided by its positive rational content."""
primpart_int(p::MPoly) = iszero(p) ? p : p / rcontent(p)

# ---------------------------------------------------------------------------
# printing

function Base.show(io::IO, p::MPoly)
    if iszero(p)
        print(io, "0"); return
    end
    es = sort!(collect(keys(p.terms)); lt = _lexless, rev = true)
    first = true
    for e in es
        c = p.terms[e]
        mono = join([k == 1 ? string(_VARS[i]) : string(_VARS[i], "^", k) for (i, k) in enumerate(e) if k > 0], "*")
        neg = c < 0
        a = abs(c)
        cs = denominator(a) == 1 ? string(numerator(a)) : string(numerator(a), "/", denominator(a))
        s = isempty(mono) ? cs : (isone(a) ? mono : cs * "*" * mono)
        if first
            print(io, neg ? "-" : "", s)
        else
            print(io, neg ? " - " : " + ", s)
        end
        first = false
    end
end
