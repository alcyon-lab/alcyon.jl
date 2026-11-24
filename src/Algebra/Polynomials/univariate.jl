# UnivariatePolynomial: dense univariate polynomials. Part of alcyon.Algebra.Polynomials.
# Authors and origin:
#  - consolidation step 2 (2026): the type, a thin wrapper of a Nemo (QQ, ZZ) or
#    AbstractAlgebra univariate polynomial, which does the arithmetic, gcd, square-free
#    factorization and resultants.
#  - the SLV port (original Maple author not recorded), src/upoly.jl: the dense helpers it
#    replaces (ueval, uderiv, udivrem, ugcd, uprim, usqfree (Yun), ushift, uscale, signvar)
#    and the provenance of taylor_shift, scale and sign_variations.
#  - h sabri, RootIsolation (PolynomialUtility.jl): transformation (= taylor_shift),
#    revPolynomial (= reversal), minusPolynomial (= reflection).

"""
    UnivariatePolynomial

A dense univariate polynomial in a named variable, a thin wrapper of a Nemo
(`QQPolyRingElem`, `ZZPolyRingElem`) or AbstractAlgebra univariate polynomial `p.p`.

    UnivariatePolynomial(coeffs, v = :x; base = QQ)   # ascending coefficients
    UnivariatePolynomial(p::MultivariatePolynomial)    # p must have at most one variable
    UnivariatePolynomial(p::Polynomials.Polynomial, v = :x)

`u(x)` evaluates `u` (exactly at rationals; also at floats and intervals). Combined with a
polynomial in another variable, or with a `MultivariatePolynomial`, the result is a
`MultivariatePolynomial`.
"""
struct UnivariatePolynomial{E<:AA.PolyRingElem,C} <: Polynomial{C,_Algebra.NN,Univariate}
    p::E
    # 2026: the coefficient domain C (an alcyon domain tag: QQ, ZZ, ...) is a type parameter, so
    # that the polynomial is a Polynomial{C,NN,Univariate}; the backend type E stays the first
    # parameter (UnivariatePolynomial{Nemo.QQPolyRingElem} keeps its meaning)
    UnivariatePolynomial{E,C}(p::E) where {E<:AA.PolyRingElem,C} = new{E,C}(p)
end
UnivariatePolynomial(p::E) where {E<:AA.PolyRingElem} = UnivariatePolynomial{E,_coefficient_tag(p)}(p)

_ubase_of(::Type{Nemo.QQPolyRingElem}) = Nemo.QQ
_ubase_of(::Type{Nemo.ZZPolyRingElem}) = Nemo.ZZ
_ubase_of(T::Type) = throw(ArgumentError("give the coefficient ring of a constant of type $T"))

function UnivariatePolynomial(cs::AbstractVector, v::Symbol = :x; base = Nemo.QQ)
    K = _coefficient_ring(base)
    R = _uring(K, v)
    return UnivariatePolynomial(R([_toring(K, c) for c in cs]))
end
UnivariatePolynomial(c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}, v::Symbol = :x; base = Nemo.QQ) = UnivariatePolynomial([c], v; base)
UnivariatePolynomial{E,C}(cs::AbstractVector, v::Symbol = :x) where {E<:AA.PolyRingElem,C} = UnivariatePolynomial(cs, v; base = _ubase_of(E))
UnivariatePolynomial{E,C}(c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}, v::Symbol = :x) where {E<:AA.PolyRingElem,C} =
    UnivariatePolynomial([c], v; base = _ubase_of(E))
UnivariatePolynomial{E,C}(u::UnivariatePolynomial{E,C}) where {E<:AA.PolyRingElem,C} = u
UnivariatePolynomial{E,C}(u::UnivariatePolynomial) where {E<:AA.PolyRingElem,C} = _uchange_base(u, _ubase_of(E))
UnivariatePolynomial{E,C}(p::MultivariatePolynomial) where {E<:AA.PolyRingElem,C} = UnivariatePolynomial{E,C}(univariate(p))
UnivariatePolynomial(u::UnivariatePolynomial) = u

"""
    univariate(p[, v]) -> UnivariatePolynomial

`p` (a polynomial in at most the variable `v`) as a univariate polynomial in `v`; without
`v`, the only variable of `p` (or `:x` for a constant).
"""
function univariate(p::MultivariatePolynomial, v::Symbol)
    vs = vars(p)
    (isempty(vs) || vs == [v]) || error("univariate: polynomial $p is not univariate in $v")
    K = AA.base_ring(p.p)
    R = _uring(K, v)
    i = _varindex(p.p, v)
    n = degree(p, v)
    n < 0 && return UnivariatePolynomial(zero(R))
    cs = [zero(K) for _ in 0:max(n, 0)]
    for (c, e) in zip(AA.coefficients(p.p), AA.exponent_vectors(p.p))
        cs[(i === nothing ? 0 : e[i])+1] = K(c)
    end
    return UnivariatePolynomial(R(cs))
end
function univariate(p::MultivariatePolynomial)
    vs = vars(p)
    length(vs) <= 1 || error("univariate: polynomial $p is not univariate")
    return univariate(p, isempty(vs) ? :x : vs[1])
end
univariate(u::UnivariatePolynomial) = u
"""    univariate(u::UnivariatePolynomial, v) -- `u` with its variable renamed to `v`"""
function univariate(u::UnivariatePolynomial, v::Symbol)
    var(u) == v && return u
    return UnivariatePolynomial(_uring(AA.base_ring(u.p), v)(collect(AA.coefficients(u.p))))
end
UnivariatePolynomial(p::MultivariatePolynomial) = univariate(p)
UnivariatePolynomial(p::MultivariatePolynomial, v::Symbol) = univariate(p, v)

"""    multivariate(u) -- `u` as a MultivariatePolynomial"""
function multivariate(u::UnivariatePolynomial)
    K = AA.base_ring(u.p)
    R = _ring_of(K, [var(u)])
    C = AA.MPolyBuildCtx(R)
    for k in AA.degree(u.p):-1:0
        c = AA.coeff(u.p, k)
        iszero(c) || AA.push_term!(C, K(c), [k])
    end
    return MultivariatePolynomial(AA.finish(C))
end
multivariate(p::MultivariatePolynomial) = p
MultivariatePolynomial(u::UnivariatePolynomial) = multivariate(u)

"""The variable of `u`."""
var(u::UnivariatePolynomial) = AA.var(parent(u.p))
symbols(u::UnivariatePolynomial) = [var(u)]
vars(u::UnivariatePolynomial) = degree(u) > 0 ? [var(u)] : Symbol[]

# ---------------------------------------------------------------------------------------
# arithmetic

# u, w in one univariate ring, or `nothing` if they need a multivariate ring
function _uunify(u::UnivariatePolynomial, w::UnivariatePolynomial)
    parent(u.p) === parent(w.p) && return u.p, w.p
    K = _common_base(AA.base_ring(u.p), AA.base_ring(w.p))
    v = var(u) == var(w) ? var(u) : degree(w) <= 0 ? var(u) : degree(u) <= 0 ? var(w) : nothing
    v === nothing && return nothing
    R = _uring(K, v)
    return R(map(K, collect(AA.coefficients(u.p)))), R(map(K, collect(AA.coefficients(w.p))))
end

for op in (:+, :-, :*)
    @eval function Base.$op(a::UnivariatePolynomial, b::UnivariatePolynomial)
        xy = _uunify(a, b)
        xy === nothing && return $op(multivariate(a), multivariate(b))
        return UnivariatePolynomial($op(xy[1], xy[2]))
    end
    @eval Base.$op(a::UnivariatePolynomial, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = $op(a, _uscalar_like(a, c))
    @eval Base.$op(c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}, a::UnivariatePolynomial) = $op(_uscalar_like(a, c), a)
    @eval Base.$op(a::UnivariatePolynomial, b::MultivariatePolynomial) = $op(multivariate(a), b)
    @eval Base.$op(a::MultivariatePolynomial, b::UnivariatePolynomial) = $op(a, multivariate(b))
end
Base.:-(a::UnivariatePolynomial) = UnivariatePolynomial(-a.p)
function _uscalar_like(a::UnivariatePolynomial, c)
    K = _base_for_scalar(AA.base_ring(a.p), c)
    return UnivariatePolynomial(_uring(K, var(a))(_toring(K, c)))
end
function Base.:^(a::UnivariatePolynomial, n::Integer)
    n < 0 && throw(DomainError(n, "negative power of a polynomial"))
    return UnivariatePolynomial(a.p^n)
end
function _uchange_base(u::UnivariatePolynomial, K)
    AA.base_ring(u.p) === K && return u
    return UnivariatePolynomial(_uring(K, var(u))(map(K, collect(AA.coefficients(u.p)))))
end
function _uscale(a::UnivariatePolynomial, c)
    K = _base_for_scalar(AA.base_ring(a.p), c)
    K isa AA.Field || (K = Nemo.QQ)
    return UnivariatePolynomial(_uchange_base(a, K).p * inv(_toring(K, c)))
end
Base.:/(a::UnivariatePolynomial, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = _uscale(a, c)
Base.://(a::UnivariatePolynomial, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = _uscale(a, c)

function Base.:(==)(a::UnivariatePolynomial, b::UnivariatePolynomial)
    xy = _uunify(a, b)
    xy === nothing && return false      # different variables, both non-constant
    return xy[1] == xy[2]
end
Base.:(==)(a::UnivariatePolynomial, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = degree(a) <= 0 && _tojulia(AA.coeff(a.p, 0)) == c
Base.:(==)(c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}, a::UnivariatePolynomial) = a == c
Base.:(==)(a::UnivariatePolynomial, b::MultivariatePolynomial) = multivariate(a) == b
Base.:(==)(a::MultivariatePolynomial, b::UnivariatePolynomial) = a == multivariate(b)
Base.isequal(a::UnivariatePolynomial, b::UnivariatePolynomial) = a == b
Base.hash(u::UnivariatePolynomial, h::UInt) = hash(multivariate(u), h)

Base.zero(::Type{UnivariatePolynomial{E,C}}) where {E<:AA.PolyRingElem,C} = UnivariatePolynomial{E,C}(0)
Base.one(::Type{UnivariatePolynomial{E,C}}) where {E<:AA.PolyRingElem,C} = UnivariatePolynomial{E,C}(1)
Base.zero(u::UnivariatePolynomial) = UnivariatePolynomial(zero(u.p))
Base.one(u::UnivariatePolynomial) = UnivariatePolynomial(one(u.p))
Base.iszero(u::UnivariatePolynomial) = iszero(u.p)
Base.isone(u::UnivariatePolynomial) = isone(u.p)
Base.copy(u::UnivariatePolynomial) = UnivariatePolynomial(deepcopy(u.p))
Base.convert(::Type{UnivariatePolynomial{E,C}}, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) where {E<:AA.PolyRingElem,C} =
    UnivariatePolynomial{E,C}(c)
Base.promote_rule(::Type{UnivariatePolynomial{E,C}}, ::Type{<:Number}) where {E<:AA.PolyRingElem,C} = UnivariatePolynomial{E,C}

isconstant(u::UnivariatePolynomial) = degree(u) <= 0
constant_value(u::UnivariatePolynomial) =
    (isconstant(u) || error("polynomial $u is not constant"); _tojulia(AA.coeff(u.p, 0)))

# ---------------------------------------------------------------------------------------
# degree, coefficients

"""    degree(u) -- the degree (-1 for the zero polynomial)"""
degree(u::UnivariatePolynomial) = AA.degree(u.p)
degree(u::UnivariatePolynomial, v::Symbol) = iszero(u) ? -1 : v == var(u) ? degree(u) : 0
ldegree(u::UnivariatePolynomial, v::Symbol = var(u)) =
    (iszero(u) || v != var(u)) ? 0 : findfirst(k -> !iszero(AA.coeff(u.p, k)), 0:degree(u)) - 1

"""    coefficients(u) -- the coefficients, ascending (Julia numbers for QQ / ZZ)"""
coefficients(u::UnivariatePolynomial) = [_tojulia(AA.coeff(u.p, k)) for k in 0:degree(u)]
coefficients(u::UnivariatePolynomial, v::Symbol) = coefficients(multivariate(u), v)
"""    coeff(u, k) -- the coefficient of x^k (a number)"""
coeff(u::UnivariatePolynomial, k::Integer) = _tojulia(AA.coeff(u.p, k))
coeff(u::UnivariatePolynomial, v::Symbol, k::Integer) = coeff(multivariate(u), v, k)
"""    leading_coefficient(u)"""
leading_coefficient(u::UnivariatePolynomial) = _tojulia(AA.leading_coefficient(u.p))
lcoeff(u::UnivariatePolynomial) = leading_coefficient(u)
lcoeff(u::UnivariatePolynomial, v::Symbol) = lcoeff(multivariate(u), v)

# ---------------------------------------------------------------------------------------
# evaluation

"""
    evaluate(u, x) / u(x)

The value of `u` at `x`: exact (a Julia `Rational{BigInt}` / `BigInt`) at integers and
rationals, by Horner's rule at other numbers (floats, intervals of alcyon.Arithmetic, ...).
"""
evaluate(u::UnivariatePolynomial, x::Union{Integer,Rational,Nemo.QQFieldElem,Nemo.ZZRingElem}) =
    _tojulia(AA.evaluate(u.p, _toring(_base_for_scalar(AA.base_ring(u.p), x), x)))
evaluate(u::UnivariatePolynomial{Nemo.ZZPolyRingElem}, x::Union{Rational,Nemo.QQFieldElem}) =
    evaluate(_uchange_base(u, Nemo.QQ), x)
function evaluate(u::UnivariatePolynomial, x)
    cs = coefficients(u)
    isempty(cs) && return zero(x)
    r = cs[end] * one(x)
    for k in length(cs)-1:-1:1
        r = r * x + cs[k]
    end
    return r
end
evaluate(u::UnivariatePolynomial, pr::Pair{Symbol}) =
    pr.first == var(u) ? evaluate(u, pr.second) : constant_value(u)
(u::UnivariatePolynomial)(x) = evaluate(u, x)
subs(u::UnivariatePolynomial, prs::Pair{Symbol}...) = subs(multivariate(u), prs...)

"""    derivative(u) -- the derivative of `u`"""
derivative(u::UnivariatePolynomial) = UnivariatePolynomial(AA.derivative(u.p))
derivative(u::UnivariatePolynomial, v::Symbol) = v == var(u) ? derivative(u) : zero(u)

# ---------------------------------------------------------------------------------------
# division, gcd

function _uunify!(a::UnivariatePolynomial, b::UnivariatePolynomial)
    xy = _uunify(a, b)
    xy === nothing && throw(ArgumentError("$a and $b are polynomials in different variables"))
    return xy
end

"""    divrem(a, b) -- quotient and remainder of the Euclidean division (over a field)"""
function Base.divrem(a::UnivariatePolynomial, b::UnivariatePolynomial)
    iszero(b) && throw(DivideError())
    x, y = _uunify!(a, b)
    q, r = AA.divrem(x, y)
    return UnivariatePolynomial(q), UnivariatePolynomial(r)
end
Base.div(a::UnivariatePolynomial, b::UnivariatePolynomial) = divrem(a, b)[1]
Base.rem(a::UnivariatePolynomial, b::UnivariatePolynomial) = divrem(a, b)[2]

function divide_exact(a::UnivariatePolynomial, b::UnivariatePolynomial)
    iszero(b) && throw(DivideError())
    x, y = _uunify!(a, b)
    ok, q = AA.divides(x, y)
    ok || error("divide_exact: division is not exact")
    return UnivariatePolynomial(q)
end
divide_exact(a::UnivariatePolynomial, c::Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}) = a / c
function divides(a::UnivariatePolynomial, b::UnivariatePolynomial)
    iszero(b) && return iszero(a)
    x, y = _uunify!(a, b)
    return AA.divides(x, y)[1]
end
divide_exact(a::AbstractAlcyonPolynomial, b::AbstractAlcyonPolynomial) = divide_exact(multivariate(a), multivariate(b))

"""
    prem(a, b) -> (r, m, q)    pseudo-remainder: m*a = q*b + r, m = lc(b)^(deg a - deg b + 1)
"""
function prem(a::UnivariatePolynomial, b::UnivariatePolynomial)
    r, m, q = prem(multivariate(a), multivariate(b), var(b))
    return univariate(r, var(b)), constant_value(m), univariate(q, var(b))
end
prem(a::AbstractAlcyonPolynomial, b::AbstractAlcyonPolynomial, v::Symbol) = prem(multivariate(a), multivariate(b), v)

"""    gcd(a, b) -- the monic gcd over a field (the backend's normalization otherwise)"""
function Base.gcd(a::UnivariatePolynomial, b::UnivariatePolynomial)
    x, y = _uunify!(a, b)
    return UnivariatePolynomial(AA.gcd(x, y))
end
function Base.lcm(a::UnivariatePolynomial, b::UnivariatePolynomial)
    x, y = _uunify!(a, b)
    return UnivariatePolynomial(AA.lcm(x, y))
end
Base.gcd(a::AbstractAlcyonPolynomial, b::AbstractAlcyonPolynomial) = gcd(multivariate(a), multivariate(b))

"""    resultant(a, b) -- the resultant of two univariate polynomials (a number)"""
function resultant(a::UnivariatePolynomial, b::UnivariatePolynomial)
    (iszero(a) || iszero(b)) && return _tojulia(zero(AA.base_ring(a.p)))
    x, y = _uunify!(a, b)
    return _tojulia(AA.resultant(x, y))
end
resultant(a::AbstractAlcyonPolynomial, b::AbstractAlcyonPolynomial, v::Symbol) =
    resultant(multivariate(a), multivariate(b), v)
"""    discriminant(u)"""
discriminant(u::UnivariatePolynomial) = _tojulia(AA.discriminant(u.p))

"""    content(u) -- the positive rational content (QQ / ZZ); the backend's content otherwise"""
content(u::UnivariatePolynomial) = content(multivariate(u))
"""    primitive_part(u) -- u / content(u): integer coefficients, gcd 1 (sign kept)"""
primitive_part(u::UnivariatePolynomial) = iszero(u) ? u : u / content(u)
# from src/Arithmetic/real_algebraic_numbers.jl (_uprim, the SLV port's `uprim`; original
# Maple author not recorded), moved here in the reorganization by concept
"""
    normalize(u::UnivariatePolynomial)

`u` scaled to integer coefficients with content 1 and a positive leading coefficient
(`primitive_part`, negated if needed); `normalize(0) == 0`. The univariate method of
`normalize` (see the multivariate method): two polynomials that differ by a
nonzero rational factor have the same normalization.
"""
function normalize(u::UnivariatePolynomial)
    iszero(u) && return u
    q = primitive_part(u)
    return leading_coefficient(q) < 0 ? -q : q
end
numer(u::UnivariatePolynomial) = univariate(numer(multivariate(u)), var(u))

"""
    squarefree_factorization(u) -> Vector{Tuple{UnivariatePolynomial,Int}}

The square-free decomposition `u = lc * prod f_k^k`: pairs `(f_k, k)`, `f_k` square-free and
pairwise coprime (monic over a field), sorted by `k` (replaces SLV's `usqfree`, Yun's
algorithm).
"""
function squarefree_factorization(u::UnivariatePolynomial)
    degree(u) <= 0 && return Tuple{typeof(u),Int}[]
    F = Nemo.factor_squarefree(u.p)
    return sort!([(UnivariatePolynomial(f), k) for (f, k) in F if AA.degree(f) > 0]; by = last)
end
"""    squarefree_part(u) -- the product of the distinct irreducible factors (monic over a field);
`one(u)` for a constant. RootIsolation's `squareFreeFactorization` (h sabri; despite its name
not a factorization) is this function."""
function squarefree_part(u::UnivariatePolynomial)
    degree(u) <= 0 && return one(u)
    g = gcd(u, derivative(u))
    return divide_exact(u, g) / leading_coefficient(divide_exact(u, g))
end
function factor(u::UnivariatePolynomial)
    degree(u) <= 0 && return Tuple{typeof(u),Int}[]
    return sort!([(UnivariatePolynomial(f), k) for (f, k) in Nemo.factor(u.p) if AA.degree(f) > 0]; by = last)
end

# ---------------------------------------------------------------------------------------
# transformations used by root isolation (and their common generalization, the linear
# fractional substitution mobius_substitution)

"""    taylor_shift(u, c) -- u(x + c) (SLV `ushift`, RootIsolation `transformation`)"""
function taylor_shift(u::UnivariatePolynomial, c)
    K = _base_for_scalar(AA.base_ring(u.p), c)
    w = _uchange_base(u, K)
    x = AA.gen(parent(w.p))
    return UnivariatePolynomial(AA.compose(w.p, x + _toring(K, c); inner = :second))
end
"""    scale(u, s) -- u(s x) (SLV `uscale`)"""
function scale(u::UnivariatePolynomial, s)
    K = _base_for_scalar(AA.base_ring(u.p), s)
    w = _uchange_base(u, K)
    sK = _toring(K, s)
    R = parent(w.p)
    return UnivariatePolynomial(R([AA.coeff(w.p, k) * sK^k for k in 0:degree(w)]))
end
"""    reversal(u) -- x^deg(u) u(1/x), the reversed coefficient list (RootIsolation `revPolynomial`;
like it, the trailing zeros of the reversed list are dropped)"""
reversal(u::UnivariatePolynomial) =
    UnivariatePolynomial(parent(u.p)(reverse([AA.coeff(u.p, k) for k in 0:degree(u)])))
"""    reflection(u) -- u(-x) (RootIsolation `minusPolynomial`)"""
reflection(u::UnivariatePolynomial) =
    UnivariatePolynomial(parent(u.p)([isodd(k) ? -AA.coeff(u.p, k) : AA.coeff(u.p, k) for k in 0:degree(u)]))
# reorganization by concept: the univariate method of mobius_substitution (multivariate.jl, from
# the PTOPO port's _homsubs)
"""
    mobius_substitution(u::UnivariatePolynomial, (a, b, c, d); degree = degree(u))

`(c x + d)^degree * u((a x + b) / (c x + d))`, `x = var(u)`: the general linear fractional
transformation, of which `taylor_shift`, `scale`, `reversal` and `reflection` are special
cases (see the multivariate method).
"""
mobius_substitution(u::UnivariatePolynomial, abcd; degree = nothing) =
    univariate(mobius_substitution(multivariate(u), var(u), abcd; degree), var(u))

"""
    sign_variations(v) -- the number of sign changes in the sequence `v`, zeros skipped
(SLV `signvar`, RootIsolation `signCount`); for a polynomial, of its coefficients.
"""
function sign_variations(v)
    cnt = 0; last = 0
    for c in v
        s = Int(sign(c))
        s == 0 && continue
        last != 0 && s != last && (cnt += 1)
        last = s
    end
    return cnt
end
sign_variations(u::UnivariatePolynomial) = sign_variations(coefficients(u))
