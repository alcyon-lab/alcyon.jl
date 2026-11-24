# MultivariatePolynomial: sparse polynomials in named variables. Part of alcyon.Algebra.Polynomials.
# Authors and origin:
#  - the SLV port (Julia port of the Maple library SLV; original author not recorded in its
#    source files; ported 2026 for alcyon), src/poly.jl (this file, moved with git mv): the API
#    (polyvar, vars, degree(p, v), coeff, coefficients, lcoeff, subs, evaluate, derivative,
#    divide_exact, prem, rem_exact, numer, content) and the algorithms prem and rem_exact.
#  - consolidation step 2 (2026): the type is a thin wrapper of a Nemo (QQ, ZZ) or
#    AbstractAlgebra multivariate polynomial, which does the arithmetic; SLV's own sparse
#    arithmetic and its global variable registry `_VARS` are gone (see rings.jl).

"""
    MultivariatePolynomial

A sparse polynomial in named variables (`Symbol`s), a thin wrapper of a Nemo
(`QQMPolyRingElem`, `ZZMPolyRingElem`) or AbstractAlgebra multivariate polynomial `p.p`.
Create variables with [`polyvar`](@ref) or [`polynomial_ring`](@ref). Polynomials in
different variables (different rings) are combined in the ring over the union of their
variables; polynomials over `ZZ` and `QQ` are combined over `QQ`.
The type over the rationals is `MultivariatePolynomial{Nemo.QQMPolyRingElem,QQ}`.
"""
struct MultivariatePolynomial{E<:AA.MPolyRingElem,C} <: Polynomial{C,_Algebra.NN,Multivariate}
    p::E
    # 2026: the coefficient domain C (an alcyon domain tag) is a type parameter, see
    # UnivariatePolynomial
    MultivariatePolynomial{E,C}(p::E) where {E<:AA.MPolyRingElem,C} = new{E,C}(p)
end
MultivariatePolynomial(p::E) where {E<:AA.MPolyRingElem} = MultivariatePolynomial{E,_coefficient_tag(p)}(p)

_base_of(::Type{Nemo.QQMPolyRingElem}) = Nemo.QQ
_base_of(::Type{Nemo.ZZMPolyRingElem}) = Nemo.ZZ
_base_of(T::Type) = throw(ArgumentError("give the coefficient ring of a constant of type $T"))

# constants live in the ring without variables
_mconst(K, c) = MultivariatePolynomial(_mring(K, Symbol[])(_toring(K, c)))

MultivariatePolynomial{E,C}(c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) where {E<:AA.MPolyRingElem,C} = _mconst(_base_of(E), c)
MultivariatePolynomial{E,C}(p::MultivariatePolynomial{E,C}) where {E<:AA.MPolyRingElem,C} = p
MultivariatePolynomial{E,C}() where {E<:AA.MPolyRingElem,C} = MultivariatePolynomial{E,C}(0)   # the zero polynomial (as in SLV)
MultivariatePolynomial{E,C}(p::AbstractAlcyonPolynomial) where {E<:AA.MPolyRingElem,C} =
    MultivariatePolynomial(_change_base(MultivariatePolynomial(p), _base_of(E)).p)
MultivariatePolynomial(c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}; base = Nemo.QQ) = _mconst(_coefficient_ring(base), c)
MultivariatePolynomial(p::MultivariatePolynomial) = p

Base.convert(::Type{MultivariatePolynomial{E,C}}, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) where {E<:AA.MPolyRingElem,C} =
    MultivariatePolynomial{E,C}(c)
Base.convert(::Type{MultivariatePolynomial{E,C}}, p::AbstractAlcyonPolynomial) where {E<:AA.MPolyRingElem,C} = MultivariatePolynomial{E,C}(p)
Base.convert(::Type{MultivariatePolynomial}, p::AbstractAlcyonPolynomial) = MultivariatePolynomial(p)
Base.promote_rule(::Type{MultivariatePolynomial{E,C}}, ::Type{<:Number}) where {E<:AA.MPolyRingElem,C} = MultivariatePolynomial{E,C}
# Base.broadcastable(p::AbstractAlcyonPolynomial) is in Polynomials.jl, backend(p) and
# base_ring(p) of every AbstractAlcyonPolynomial in rings.jl (reorganization by concept)

"""The variables of the ring of `p` (they need not occur in `p`); see [`vars`](@ref)."""
symbols(p::MultivariatePolynomial) = AA.symbols(parent(p.p))

# ---------------------------------------------------------------------------------------
# rings: lifting to a common ring

# p (a backend element) in the backend ring R: R has all variables in which p has a nonzero
# exponent, and a coefficient ring containing that of p
function _lift(p::AA.MPolyRingElem, R)
    parent(p) === R && return p
    sv = AA.symbols(parent(p)); rv = AA.symbols(R)
    idx = [findfirst(==(s), rv) for s in sv]
    K = AA.base_ring(R)
    n = length(rv)
    C = AA.MPolyBuildCtx(R)
    for (c, e) in zip(AA.coefficients(p), AA.exponent_vectors(p))
        f = zeros(Int, n)
        for (j, k) in enumerate(e)
            k == 0 && continue
            idx[j] === nothing && throw(ArgumentError("variable $(sv[j]) is not in the ring $R"))
            f[idx[j]] = k
        end
        AA.push_term!(C, K(c), f)
    end
    return AA.finish(C)
end

_ring_of(K, vs) = _mring(K, vs)

# p, q as elements of one common ring
function _unify(p::AA.MPolyRingElem, q::AA.MPolyRingElem)
    Rp, Rq = parent(p), parent(q)
    Rp === Rq && return p, q
    K = _common_base(AA.base_ring(Rp), AA.base_ring(Rq))
    R = _ring_of(K, _union_vars(AA.symbols(Rp), AA.symbols(Rq)))
    return _lift(p, R), _lift(q, R)
end

# p in the ring with the extra variables vs
function _with_vars(p::AA.MPolyRingElem, vs::Vector{Symbol})
    sv = AA.symbols(parent(p))
    issubset(vs, sv) && return p
    return _lift(p, _ring_of(AA.base_ring(parent(p)), _union_vars(sv, vs)))
end

# p with coefficients in K (ZZ -> QQ)
function _change_base(p::MultivariatePolynomial, K)
    Kp = AA.base_ring(p.p)
    Kp === K && return p
    return MultivariatePolynomial(_lift(p.p, _ring_of(K, AA.symbols(parent(p.p)))))
end

_varindex(p::AA.MPolyRingElem, v::Symbol) = findfirst(==(v), AA.symbols(parent(p)))

# ---------------------------------------------------------------------------------------
# arithmetic (delegated to the backend)

for op in (:+, :-, :*)
    @eval function Base.$op(a::MultivariatePolynomial, b::MultivariatePolynomial)
        x, y = _unify(a.p, b.p)
        return MultivariatePolynomial($op(x, y))
    end
    @eval Base.$op(a::MultivariatePolynomial, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = $op(a, _scalar_like(a, c))
    @eval Base.$op(c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}, a::MultivariatePolynomial) = $op(_scalar_like(a, c), a)
end
Base.:-(a::MultivariatePolynomial) = MultivariatePolynomial(-a.p)

# the scalar c as a constant polynomial compatible with a
function _scalar_like(a::MultivariatePolynomial, c)
    K = _base_for_scalar(AA.base_ring(a.p), c)
    return MultivariatePolynomial(_ring_of(K, Symbol[])(_toring(K, c)))
end

function Base.:^(a::MultivariatePolynomial, n::Integer)
    n < 0 && throw(DomainError(n, "negative power of a polynomial"))
    return MultivariatePolynomial(a.p^n)
end

# division by a scalar (over ZZ the result is over QQ)
function _scale(a::MultivariatePolynomial, c)
    K = _base_for_scalar(AA.base_ring(a.p), c)
    K isa AA.Field || (K = Nemo.QQ)
    b = _change_base(a, K)
    return MultivariatePolynomial(b.p * inv(_toring(K, c)))
end
Base.:/(a::MultivariatePolynomial, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = _scale(a, c)
Base.://(a::MultivariatePolynomial, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = _scale(a, c)

function Base.:(==)(a::MultivariatePolynomial, b::MultivariatePolynomial)
    x, y = _unify(a.p, b.p)
    return x == y
end
Base.:(==)(a::MultivariatePolynomial, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = isconstant(a) && constant_value(a) == c
Base.:(==)(c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}, a::MultivariatePolynomial) = a == c
Base.isequal(a::MultivariatePolynomial, b::MultivariatePolynomial) = a == b

# a hash that only depends on the polynomial (not on its ring)
function Base.hash(a::MultivariatePolynomial, h::UInt)
    sv = AA.symbols(parent(a.p))
    terms = [(sort!([(sv[i], k) for (i, k) in enumerate(e) if k > 0]), _tojulia(c))
             for (c, e) in zip(AA.coefficients(a.p), AA.exponent_vectors(a.p))]
    return hash(sort!(terms; by = t -> (string(t[1]), t[2] isa Real ? t[2] : 0)), hash(:MultivariatePolynomial, h))
end

Base.zero(::Type{MultivariatePolynomial{E,C}}) where {E<:AA.MPolyRingElem,C} = MultivariatePolynomial{E,C}(0)
Base.one(::Type{MultivariatePolynomial{E,C}}) where {E<:AA.MPolyRingElem,C} = MultivariatePolynomial{E,C}(1)
Base.zero(a::MultivariatePolynomial) = MultivariatePolynomial(zero(a.p))
Base.one(a::MultivariatePolynomial) = MultivariatePolynomial(one(a.p))
Base.iszero(a::MultivariatePolynomial) = iszero(a.p)
Base.isone(a::MultivariatePolynomial) = isone(a.p)
Base.copy(a::MultivariatePolynomial) = MultivariatePolynomial(deepcopy(a.p))

"""    isconstant(p) -- true if no variable occurs in `p`"""
isconstant(p::MultivariatePolynomial) = AA.is_constant(p.p)
isconstant(::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = true
"""Value of a constant polynomial (a Julia number for QQ / ZZ coefficients)."""
constant_value(p::MultivariatePolynomial) =
    (isconstant(p) || error("polynomial $p is not constant"); _tojulia(AA.constant_coefficient(p.p)))
constant_value(c::Number) = Rational{BigInt}(c)
constant_value(c::Union{Nemo.QQFieldElem,Nemo.ZZRingElem}) = Rational{BigInt}(c)

"""    vars(p) -> Vector{Symbol}
The variables occurring in `p` (Maple's `indets`), in the order of the ring of `p`."""
function vars(p::MultivariatePolynomial)
    sv = AA.symbols(parent(p.p))
    used = falses(length(sv))
    for e in AA.exponent_vectors(p.p), (i, k) in enumerate(e)
        k > 0 && (used[i] = true)
    end
    return sv[used]
end
vars(::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = Symbol[]

"""    degree(p, v::Symbol)
Degree of `p` in `v` (-1 for the zero polynomial)."""
function degree(p::MultivariatePolynomial, v::Symbol)
    iszero(p) && return -1
    i = _varindex(p.p, v)
    return i === nothing ? 0 : AA.degree(p.p, i)
end
"""    degree(p)  -- total degree (Maple `degree(p)`), -1 for the zero polynomial"""
degree(p::MultivariatePolynomial) = iszero(p) ? -1 : AA.total_degree(p.p)
degree(c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}, args...) = iszero(c) ? -1 : 0

"""    ldegree(p, v) -- the lowest degree of `v` in `p`"""
function ldegree(p::MultivariatePolynomial, v::Symbol)
    iszero(p) && return 0
    i = _varindex(p.p, v)
    i === nothing && return 0
    return minimum(e[i] for e in AA.exponent_vectors(p.p))
end

"""    coeff(p, v, k) -> MultivariatePolynomial
Coefficient of `v^k` in `p` (a polynomial in the other variables)."""
function coeff(p::MultivariatePolynomial, v::Symbol, k::Integer)
    i = _varindex(p.p, v)
    i === nothing && return k == 0 ? p : zero(p)
    return MultivariatePolynomial(AA.coeff(p.p, [i], [Int(k)]))
end

"""    coefficients(p, v) -> Vector  (ascending: entry k+1 is the coefficient of v^k)"""
function coefficients(p::MultivariatePolynomial, v::Symbol)
    n = degree(p, v)
    n < 0 && return typeof(p)[]
    i = _varindex(p.p, v)
    i === nothing && return [p]
    R = parent(p.p)
    K = AA.base_ring(R)
    ctx = [AA.MPolyBuildCtx(R) for _ in 0:n]
    for (c, e) in zip(AA.coefficients(p.p), AA.exponent_vectors(p.p))
        k = e[i]
        f = copy(e); f[i] = 0
        AA.push_term!(ctx[k+1], K(c), f)
    end
    return [MultivariatePolynomial(AA.finish(C)) for C in ctx]
end

"""    from_coefficients(cs, v) -- sum of cs[k+1] * v^k (cs ascending)"""
function from_coefficients(cs::AbstractVector, v::Symbol; base = Nemo.QQ)
    x = polyvar(v; base)
    r = zero(x)
    xp = one(x)
    for c in cs
        r = r + c * xp
        xp = xp * x
    end
    return r
end

"""    lcoeff(p, v) -- the leading coefficient of `p` in `v` (a polynomial)"""
lcoeff(p::MultivariatePolynomial, v::Symbol) = coeff(p, v, degree(p, v))
lcoeff(c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}, args...) = Rational{BigInt}(c)

"""Leading coefficient (a number) of a univariate (or constant) polynomial."""
function lcoeff(p::MultivariatePolynomial)
    vs = vars(p)
    isempty(vs) && return constant_value(p)
    length(vs) == 1 || error("lcoeff(p) needs a univariate polynomial")
    return constant_value(lcoeff(p, vs[1]))
end

"""
    leading_coefficient(p) -- the coefficient of the leading term of `p` in the lexicographic
order of its ring (Maple's `lcoeff` of a multivariate polynomial); a number.
"""
leading_coefficient(p::MultivariatePolynomial) = iszero(p) ? _tojulia(zero(AA.base_ring(p.p))) :
    _tojulia(AA.leading_coefficient(p.p))

"""    subs(p, v => val, ...)
Substitute numbers or polynomials for variables (one after the other)."""
function subs(p::MultivariatePolynomial, prs::Pair{Symbol}...)
    r = p
    for pr in prs
        r = _subs1(r, pr.first, pr.second)
    end
    return r
end
subs(c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}, prs::Pair{Symbol}...) = MultivariatePolynomial(c)

function _subs1(p::MultivariatePolynomial, v::Symbol, val)
    i = _varindex(p.p, v)
    (i === nothing || AA.degree(p.p, i) <= 0) && return p
    if val isa Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}
        K = _base_for_scalar(AA.base_ring(p.p), val)
        q = _change_base(p, K)
        return MultivariatePolynomial(AA.evaluate(q.p, [i], [_toring(K, val)]))
    end
    # Horner with a polynomial value (SLV)
    cs = coefficients(p, v)
    r = zero(p)
    valp = MultivariatePolynomial(val)
    for k in length(cs):-1:1
        r = r * valp + cs[k]
    end
    return r
end

# from src/Geometry/Curves/parametric_curves.jl (_homsubs(f, T, t0, d) = the map
# (t0 T + 1) / (T - t0); the PTOPO port of Christina Katsamaki's Maple package), moved here and
# generalized to any (a, b, c, d) in the reorganization by concept
"""
    mobius_substitution(p, v::Symbol, (a, b, c, d); degree = degree(p, v)) -> MultivariatePolynomial

The homogenized substitution of the linear fractional (Möbius) map `v -> (a v + b) / (c v + d)`
into `p`: `(c v + d)^degree * p((a v + b) / (c v + d))`, a polynomial when `degree >= deg_v p`.
Its special cases are the transformations of univariate.jl: `(1, s, 0, 1)` is `taylor_shift`
by `s`, `(s, 0, 0, 1)` is `scale` by `s`, `(-1, 0, 0, 1)` is `reflection`, `(0, 1, 1, 0)` with
`degree = deg p` is `reversal` (for `p(0) != 0`). For a `UnivariatePolynomial`:
`mobius_substitution(u, (a, b, c, d); degree)`.
"""
function mobius_substitution(p::MultivariatePolynomial, v::Symbol, abcd; degree = nothing)
    a, b, c, d = abcd
    cs = coefficients(p, v)
    n = degree === nothing ? length(cs) - 1 : degree
    n >= length(cs) - 1 || throw(ArgumentError("mobius_substitution: degree $n < the degree of p in $v"))
    Tv = polyvar(v)
    r = zero(p)
    for k in 0:length(cs)-1
        r = r + cs[k+1] * (a * Tv + b)^k * (c * Tv + d)^(n - k)
    end
    r
end

"""Evaluate a polynomial whose variables are all assigned (a number)."""
evaluate(p::MultivariatePolynomial, prs::Pair{Symbol}...) = constant_value(subs(p, prs...))

"""    derivative(p, v) -- the derivative of `p` with respect to `v`"""
function derivative(p::MultivariatePolynomial, v::Symbol)
    i = _varindex(p.p, v)
    i === nothing && return zero(p)
    return MultivariatePolynomial(AA.derivative(p.p, i))
end

"""    divide_exact(a, b) -> a / b
Exact division in K[vars]; an error if `b` does not divide `a` (Maple `divide`)."""
function divide_exact(a::MultivariatePolynomial, b::MultivariatePolynomial)
    iszero(b) && throw(DivideError())
    isconstant(b) && return a / AA.constant_coefficient(b.p)
    x, y = _unify(a.p, b.p)
    ok, q = AA.divides(x, y)
    ok || error("divide_exact: division is not exact")
    return MultivariatePolynomial(q)
end
divide_exact(a::MultivariatePolynomial, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = a / c
"""    divides(a, b) -- true if `b` divides `a` exactly"""
function divides(a::MultivariatePolynomial, b::MultivariatePolynomial)
    iszero(b) && return iszero(a)
    x, y = _unify(a.p, b.p)
    return AA.divides(x, y)[1]
end

"""    prem(a, b, v) -> (r, m, q)
Maple's pseudo-remainder: m*a = q*b + r with m = lcoeff(b,v)^(deg(a)-deg(b)+1).
From the SLV port (src/poly.jl)."""
function prem(a::MultivariatePolynomial, b::MultivariatePolynomial, v::Symbol)
    da, db = degree(a, v), degree(b, v)
    db < 0 && throw(DivideError())
    if da < db
        return a, one(a), zero(a)
    end
    lb = lcoeff(b, v)
    x = MultivariatePolynomial(AA.gens(_ring_of(AA.base_ring(a.p), [v]))[1])
    r = a
    q = zero(a)
    for k in da:-1:db
        c = coeff(r, v, k)
        iszero(c) && (r = r * lb; q = q * lb; continue)
        t = c * x^(k - db)
        r = r * lb - t * b
        q = q * lb + t
    end
    return r, lb^(da - db + 1), q
end

"""    rem_exact(a, b, v)
Remainder of `a` by `b` in `v` when all leading-coefficient divisions are exact
(Maple `rem` for the cases used in StHa). From the SLV port (src/poly.jl)."""
function rem_exact(a::MultivariatePolynomial, b::MultivariatePolynomial, v::Symbol)
    db = degree(b, v)
    lb = lcoeff(b, v)
    x = MultivariatePolynomial(AA.gens(_ring_of(AA.base_ring(a.p), [v]))[1])
    r = a
    while degree(r, v) >= db && !iszero(r)
        k = degree(r, v)
        t = divide_exact(lcoeff(r, v), lb) * x^(k - db)
        r = r - t * b
    end
    return r
end

"""    resultant(a, b, v)
Sylvester resultant of `a` and `b` with respect to `v` (same convention as Maple)."""
function resultant(a::MultivariatePolynomial, b::MultivariatePolynomial, v::Symbol)
    (iszero(a) || iszero(b)) && return zero(a)
    m, n = degree(a, v), degree(b, v)
    m == 0 && return a^n
    n == 0 && return b^m
    x, y = _unify(a.p, b.p)
    i = _varindex(x, v)
    if x isa Union{Nemo.QQMPolyRingElem,Nemo.ZZMPolyRingElem}
        return MultivariatePolynomial(Nemo.resultant(x, y, i))
    end
    return bareiss_det(sylvester_matrix(a, b, v))   # generic coefficient rings
end

"""    discriminant(p, v) -- the discriminant of `p` with respect to `v`"""
function discriminant(p::MultivariatePolynomial, v::Symbol)
    n = degree(p, v)
    n <= 0 && return one(p)
    r = resultant(p, derivative(p, v), v)
    s = iseven(div(n * (n - 1), 2)) ? 1 : -1
    return divide_exact(r, lcoeff(p, v)) * s
end

"""    gcd(a, b) -- greatest common divisor (by the backend), normalized as the backend does"""
function Base.gcd(a::MultivariatePolynomial, b::MultivariatePolynomial)
    x, y = _unify(a.p, b.p)
    return MultivariatePolynomial(AA.gcd(x, y))
end
function Base.lcm(a::MultivariatePolynomial, b::MultivariatePolynomial)
    (iszero(a) || iszero(b)) && return zero(a)
    return divide_exact(a * b, gcd(a, b))
end

# ---------------------------------------------------------------------------------------
# content / primitive part / numer (SLV: rcontent, primpart_int, numer)

"""
    content(p) -- the positive rational content of `p` (gcd of the numerators of its
coefficients over the lcm of their denominators); for other coefficient rings, the
backend's content. `p / content(p)` is a primitive integer polynomial.
"""
function content(p::MultivariatePolynomial)
    K = AA.base_ring(p.p)
    K isa Union{Nemo.QQField,Nemo.ZZRing} || return AA.content(p.p)
    iszero(p) && return zero(Rational{BigInt})
    g = zero(BigInt); l = one(BigInt)
    for c in AA.coefficients(p.p)
        q = Rational{BigInt}(c)
        g = gcd(g, numerator(q)); l = lcm(l, denominator(q))
    end
    return g // l
end

"""    primitive_part(p) -- p divided by its positive content (a primitive integer polynomial over QQ)"""
primitive_part(p::MultivariatePolynomial) = iszero(p) ? p : p / content(p)

# ---------------------------------------------------------------------------------------
# normalize, content with respect to a variable, mgcd
# From the PTOPO port (Julia port, 2026, of Christina Katsamaki's Maple package PTOPO):
# `_normalize`, `_content(p, v)` and `mgcd` of packages/Geometry/curves.jl (formerly
# packages/Geometry/PTOPO/src/PTOPO.jl), moved here in consolidation step 4.

"""
    normalize(p::MultivariatePolynomial)

`p` scaled to integer coefficients with content 1 and a positive leading coefficient (in the
backend's monomial order, see `leading_coefficient`); `normalize(0) == 0`. Two polynomials
that differ by a nonzero rational factor have the same normalization. (This is a method of
`LinearAlgebra.normalize`, so the two names do not clash.)

From the PTOPO port (`_normalize` of curves.jl), consolidation step 4.
"""
function normalize(p::MultivariatePolynomial)
    iszero(p) && return p
    q = primitive_part(p)
    return leading_coefficient(q) < 0 ? -q : q
end

"""
    content(p, v::Symbol)

The content of `p` with respect to the variable `v`: the gcd of the coefficients of `p` as a
polynomial in `v` (polynomials in the other variables), normalized (`normalize`); 1 when the
coefficients have no common factor, 0 for `p == 0`. Example: `content(2x*y + 4y, :x) == y`.

From the PTOPO port (`_content` of curves.jl), consolidation step 4.
"""
function content(p::MultivariatePolynomial, v::Symbol)
    g = zero(p)
    for c in coefficients(p, v)
        g = mgcd(g, c)
        isconstant(g) && !iszero(g) && return one(p)
    end
    return g
end

"""
    mgcd(a, b)

The greatest common divisor of two multivariate polynomials, normalized (`normalize`: integer
coefficients, content 1, positive leading coefficient); `mgcd(a, 0) == normalize(a)`.

Provenance: written for the PTOPO port (Maple's PTOPO used Maple's `gcd`) as a recursive
primitive-PRS gcd over the variables (content and primitive part with respect to the first
variable, pseudo-remainder sequence of the primitive parts, univariate gcd in the last
variable). Consolidation step 4: it is now the backend's `gcd` followed by `normalize`; on the
curves tests (29 calls) and on 800 random cases both gave identical results.
"""
mgcd(a::MultivariatePolynomial, b::MultivariatePolynomial) = normalize(gcd(a, b))

# from src/Geometry/Curves/parametric_curves.jl (_reduce; the PTOPO port of Christina
# Katsamaki's Maple package), moved here in the reorganization by concept; the joint content is
# computed with `content` (it was lcm of the denominators over gcd of the numerators, inline)
"""
    normalize_fraction(num, den, v::Symbol) -> (num, den)

The rational function `num / den` of polynomials in the single variable `v` in lowest terms:
the gcd of `num` and `den` cancelled, both divided by their joint content
`gcd(content(num), content(den))` (so the coefficients are integers with no common factor,
and the value of the fraction is unchanged), and the leading coefficient of `den` (in `v`)
positive. `(0, 1)` for `num == 0`; an error for `den == 0`. The fraction form of
[`normalize`](@ref).
"""
function normalize_fraction(num::MultivariatePolynomial, den::MultivariatePolynomial, v::Symbol)
    iszero(den) && error("zero denominator")
    iszero(num) && return zero(num), one(num)
    g = multivariate(gcd(univariate(num, v), univariate(den, v)))
    num, den = divide_exact(num, g), divide_exact(den, g)
    # integer coefficients, positive leading coefficient of the denominator
    c = gcd(content(num), content(den))
    num, den = num / c, den / c
    if constant_value(lcoeff(den, v)) < 0
        num, den = -num, -den
    end
    num, den
end
normalize_fraction(num::AbstractAlcyonPolynomial, den::AbstractAlcyonPolynomial, v::Symbol) =
    normalize_fraction(multivariate(num), multivariate(den), v)

"""    numer(p) -- a polynomial with integer coefficients, a positive multiple of p (Maple `numer`)"""
function numer(p::MultivariatePolynomial)
    iszero(p) && return p
    l = one(BigInt)
    for c in AA.coefficients(p.p)
        l = lcm(l, denominator(Rational{BigInt}(c)))
    end
    return p * l
end

# ---------------------------------------------------------------------------------------
# square-free decomposition and factorization (by the backend)

"""
    squarefree_factorization(p) -> Vector{Tuple{P,Int}}

The square-free decomposition `p = c * prod f_k^k` (the constant `c` is dropped): the pairs
`(f_k, k)` with `f_k` square-free, pairwise coprime, normalized by the backend (monic over
QQ in the univariate case, primitive over ZZ), sorted by `k`.
"""
function squarefree_factorization(p::MultivariatePolynomial)
    isconstant(p) && return Tuple{typeof(p),Int}[]
    F = Nemo.factor_squarefree(p.p)
    L = [(MultivariatePolynomial(f), k) for (f, k) in F if !AA.is_constant(f)]
    return sort!(L; by = last)
end
"""    squarefree_part(p) -- the product of the distinct irreducible factors of p"""
squarefree_part(p::MultivariatePolynomial) =
    isconstant(p) ? one(p) : prod(f for (f, _) in squarefree_factorization(p))
"""    is_squarefree(p)"""
is_squarefree(p::AbstractAlcyonPolynomial) = all(k == 1 for (_, k) in squarefree_factorization(p))
"""    factor(p) -> Vector{Tuple{P,Int}} -- the irreducible factors with multiplicities (the
constant factor is dropped); only for QQ and ZZ coefficients (FLINT)."""
function factor(p::MultivariatePolynomial)
    isconstant(p) && return Tuple{typeof(p),Int}[]
    F = Nemo.factor(p.p)
    return sort!([(MultivariatePolynomial(f), k) for (f, k) in F if !AA.is_constant(f)]; by = last)
end
