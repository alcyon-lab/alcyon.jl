# Conversions between the polynomial types of alcyon and Nemo, AbstractAlgebra and
# Polynomials.jl. Part of alcyon.Algebra.Polynomials. Written in consolidation step 2 (2026) by
# Zafeirakis Zafeirakopoulos.

"""
    to_nemo(p) -- the backend polynomial of `p` (a Nemo polynomial for QQ / ZZ coefficients)
"""
to_nemo(p::AbstractAlcyonPolynomial) = p.p

"""
    to_abstractalgebra(p) -- `p` as a polynomial of AbstractAlgebra's generic implementation
(coefficients in `AbstractAlgebra.QQ` = `Rational{BigInt}` resp. `AbstractAlgebra.ZZ`)
"""
function to_abstractalgebra(u::UnivariatePolynomial)
    K = AA.base_ring(u.p)
    L = K isa Nemo.QQField ? AA.QQ : K isa Nemo.ZZRing ? AA.ZZ : K
    R, _ = AA.polynomial_ring(L, var(u); cached = false)
    return R([L(_tojulia(AA.coeff(u.p, k))) for k in 0:degree(u)])
end
function to_abstractalgebra(p::MultivariatePolynomial)
    K = AA.base_ring(p.p)
    L = K isa Nemo.QQField ? AA.QQ : K isa Nemo.ZZRing ? AA.ZZ : K
    R, _ = AA.polynomial_ring(L, AA.symbols(parent(p.p)); internal_ordering = :lex, cached = false)
    C = AA.MPolyBuildCtx(R)
    for (c, e) in zip(AA.coefficients(p.p), AA.exponent_vectors(p.p))
        AA.push_term!(C, L(_tojulia(c)), e)
    end
    return AA.finish(C)
end

# backend elements of a generic AbstractAlgebra ring over AbstractAlgebra's QQ / ZZ are mapped
# to Nemo (the backend of alcyon's QQ / ZZ)
function _nemo_base(K)
    K === AA.QQ && return Nemo.QQ
    K === AA.ZZ && return Nemo.ZZ
    return K
end

"""
    UnivariatePolynomial(p::AbstractAlgebra.PolyRingElem)
    MultivariatePolynomial(p::AbstractAlgebra.MPolyRingElem)

Wrap a Nemo / AbstractAlgebra polynomial. Polynomials over AbstractAlgebra's `QQ` / `ZZ`
(`Rational{BigInt}`, `BigInt`) are converted to Nemo's.
"""
function UnivariatePolynomial(p::AA.PolyRingElem, ::Val{:convert})
    K = AA.base_ring(p)
    L = _nemo_base(K)
    L === K && return UnivariatePolynomial{typeof(p),_coefficient_tag(p)}(p)
    R = _uring(L, AA.var(parent(p)))
    return UnivariatePolynomial(R([L(c) for c in AA.coefficients(p)]))
end
function MultivariatePolynomial(p::AA.MPolyRingElem, ::Val{:convert})
    K = AA.base_ring(p)
    L = _nemo_base(K)
    L === K && return MultivariatePolynomial{typeof(p),_coefficient_tag(p)}(p)
    return MultivariatePolynomial(_lift_base(p, _ring_of(L, AA.symbols(parent(p)))))
end
function _lift_base(p, R)
    K = AA.base_ring(R)
    C = AA.MPolyBuildCtx(R)
    for (c, e) in zip(AA.coefficients(p), AA.exponent_vectors(p))
        AA.push_term!(C, K(c), e)
    end
    return AA.finish(C)
end
UnivariatePolynomial(p::AA.Generic.Poly) = UnivariatePolynomial(p, Val(:convert))
MultivariatePolynomial(p::AA.Generic.MPoly) = MultivariatePolynomial(p, Val(:convert))

"""
    UnivariatePolynomial(p::Polynomials.AbstractPolynomial, v = indeterminate(p); base = QQ)
    univariate(p::Polynomials.AbstractPolynomial)

A Polynomials.jl polynomial as an alcyon polynomial (exact: integer and rational coefficients
only), in the variable `v`, by default the indeterminate of `p` (it was `:x`; the same for
the usual `Polynomial([...])`).
"""
UnivariatePolynomial(p::PolynomialsJL.AbstractPolynomial,
                     v::Symbol = Symbol(PolynomialsJL.indeterminate(p)); base = Nemo.QQ) =
    UnivariatePolynomial(collect(PolynomialsJL.coeffs(p)), v; base)
univariate(p::PolynomialsJL.AbstractPolynomial) = UnivariatePolynomial(p)

"""
    to_polynomials_jl(u, T = Rational{BigInt}) -> Polynomials.Polynomial{T}

`u` as a Polynomials.jl `Polynomial` with coefficients of type `T`.
"""
to_polynomials_jl(u::UnivariatePolynomial, ::Type{T} = Rational{BigInt}) where {T} =
    PolynomialsJL.Polynomial(T[T(c) for c in coefficients(u)], var(u))
to_polynomials_jl(p::MultivariatePolynomial, ::Type{T} = Rational{BigInt}) where {T} = to_polynomials_jl(univariate(p), T)

# `u` converted back to the polynomial type of `p` (a Polynomials.jl `Polynomial` for a
# Polynomials.jl `p`, `u` itself for an alcyon `p`): functions that accept both kinds of
# polynomials, such as h sabri's root-isolation API, return their result this way
# (reorganization by concept: it replaces `_u` / `_back` of RootIsolation's PolynomialUtility,
# h sabri, whose `_u` is `univariate`).
_convert_like(u::UnivariatePolynomial, ::AbstractAlcyonPolynomial) = u
_convert_like(u::UnivariatePolynomial, ::PolynomialsJL.AbstractPolynomial) = to_polynomials_jl(u)

Base.convert(::Type{PolynomialsJL.Polynomial}, u::UnivariatePolynomial) = to_polynomials_jl(u)
Base.convert(::Type{PolynomialsJL.Polynomial{T}}, u::UnivariatePolynomial) where {T} = to_polynomials_jl(u, T)
Base.convert(::Type{PolynomialsJL.Polynomial{T,X}}, u::UnivariatePolynomial) where {T,X} =
    PolynomialsJL.Polynomial{T,X}(T[T(c) for c in coefficients(u)])
