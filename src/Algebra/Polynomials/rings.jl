# Coefficient rings and polynomial rings of alcyon.Algebra.Polynomials.
# Written by Zafeirakis Zafeirakopoulos in consolidation step 2 (2026). It replaces the
# module-global variable registry (`_VARS`, `_VARIDX`) of the SLV port: every polynomial lives
# in a polynomial ring with its own variable set; the rings are created on demand and cached by
# (coefficient ring, variable names). Results never depend on the order in which rings were created.

# QQRat (= Rational{BigInt}) is defined in src/Algebra/symbols.jl (alcyon.Algebra) and
# imported by Polynomials.jl (it was defined here until the reorganization by concept).

# ---------------------------------------------------------------------------------------
# coefficient rings

"""
    _coefficient_ring(R)

The Nemo / AbstractAlgebra ring for a coefficient ring given as an alcyon symbol (`QQ`, `ZZ`),
an alcyon `Ring`/`Field`, a Nemo / AbstractAlgebra ring, or a Julia number type.
"""
_coefficient_ring(R) = backend(R)

# Julia value of a coefficient: Nemo's QQ / ZZ elements become Rational{BigInt} / BigInt;
# elements of other rings are returned as they are.
_tojulia(c::Nemo.QQFieldElem) = QQRat(c)
_tojulia(c::Nemo.ZZRingElem) = BigInt(c)
_tojulia(c) = c

# a scalar (Julia number or Nemo/AbstractAlgebra coefficient) as an element of the ring K
_toring(K, c) = K(c)
_toring(K::Nemo.QQField, c::Rational) = K(numerator(c), denominator(c))

const _Scalar = Union{Number,Nemo.QQFieldElem,Nemo.ZZRingElem}

# the coefficient ring of two polynomials combined: equal, or ZZ and QQ -> QQ
function _common_base(K1, K2)
    K1 === K2 && return K1
    K1 == K2 && return K1
    Set((K1, K2)) == Set((Nemo.ZZ, Nemo.QQ)) && return Nemo.QQ
    throw(ArgumentError("cannot combine polynomials with coefficients in $K1 and in $K2"))
end

# the coefficient ring needed to hold `c` together with a polynomial over K
_base_for_scalar(K, c) = K
_base_for_scalar(K::Nemo.ZZRing, c::Union{Rational,Nemo.QQFieldElem}) = Nemo.QQ
_base_for_scalar(K::Nemo.ZZRing, c::AbstractFloat) =
    throw(ArgumentError("cannot combine a polynomial over ZZ with the float $c"))
_base_for_scalar(K::Nemo.QQField, c::AbstractFloat) =
    throw(ArgumentError("cannot combine a polynomial over QQ with the float $c; use a Rational"))

# ---------------------------------------------------------------------------------------
# the ring cache (per-ring variable sets, created on demand)

const _RING_LOCK = ReentrantLock()
const _MRINGS = Dict{Tuple{Any,Vector{Symbol}},Any}()
const _URINGS = Dict{Tuple{Any,Symbol},Any}()

# Nemo rings wrap C objects: they must not survive precompilation, so the cache starts empty
# at every load.
function __init__()
    lock(_RING_LOCK) do
        empty!(_MRINGS); empty!(_URINGS)
    end
end

"""
    _mring(K, vars) -> the backend multivariate ring K[vars] (lex order, cached)
"""
function _mring(K, vs::AbstractVector{Symbol})
    key = (K, collect(Symbol, vs))
    lock(_RING_LOCK) do
        get!(_MRINGS, key) do
            Nemo.polynomial_ring(K, copy(key[2]); internal_ordering = :lex, cached = false)[1]
        end
    end
end

"""
    _uring(K, v) -> the backend univariate ring K[v] (cached)
"""
function _uring(K, v::Symbol)
    lock(_RING_LOCK) do
        get!(_URINGS, (K, v)) do
            Nemo.polynomial_ring(K, v; cached = false)[1]
        end
    end
end

# variables of the ring holding both variable sets: the larger one when one contains the
# other, otherwise the sorted union (so the result does not depend on the argument order)
function _union_vars(va::Vector{Symbol}, vb::Vector{Symbol})
    va == vb && return va
    issubset(vb, va) && return va
    issubset(va, vb) && return vb
    return sort!(union(va, vb))
end

# ---------------------------------------------------------------------------------------
# polynomial rings as objects

"""
    PolynomialRing

A polynomial ring of alcyon: a coefficient ring and named variables. Create one with
[`polynomial_ring`](@ref); `R(c)` is a constant, `gens(R)` the variables. Two rings with the
same coefficient ring and variables are the same (cached) ring; rings with different
variables coexist.
"""
struct PolynomialRing{B}
    backend::B            # Nemo / AbstractAlgebra polynomial ring
end
backend(R::PolynomialRing) = R.backend
"""
    base_ring(R::PolynomialRing)
    base_ring(p::AbstractAlcyonPolynomial)

The coefficient ring (a Nemo / AbstractAlgebra ring, e.g. `Nemo.QQ`) of a polynomial ring or
of a polynomial.
"""
base_ring(R::PolynomialRing) = AA.base_ring(R.backend)
# the methods for polynomials (both types; moved from multivariate.jl in the reorganization by
# concept, so that base_ring(p) is next to its docstring)
base_ring(p::AbstractAlcyonPolynomial) = AA.base_ring(p.p)
backend(p::AbstractAlcyonPolynomial) = p.p
symbols(R::PolynomialRing) = R.backend isa AA.PolyRing ? [AA.var(R.backend)] : AA.symbols(R.backend)
Base.:(==)(R::PolynomialRing, S::PolynomialRing) = R.backend === S.backend
Base.hash(R::PolynomialRing, h::UInt) = hash(objectid(R.backend), h)

"""
    polynomial_ring(K, vars::Vector{Symbol}) -> (R, [x1, x2, ...])   # multivariate
    polynomial_ring(K, v::Symbol)            -> (R, x)               # univariate

The polynomial ring over the coefficient ring `K` (alcyon's `QQ`/`ZZ`, a Nemo /
AbstractAlgebra ring, `Rational`/`Integer`) in the given variables, and its generators
(`MultivariatePolynomial`s, resp. a `UnivariatePolynomial`). The ring is cached.
"""
function polynomial_ring(K, vs::AbstractVector{Symbol})
    R = _mring(_coefficient_ring(K), vs)
    return PolynomialRing(R), [MultivariatePolynomial(g) for g in AA.gens(R)]
end
polynomial_ring(K, vs::AbstractVector{<:AbstractString}) = polynomial_ring(K, Symbol.(vs))
function polynomial_ring(K, v::Symbol)
    R = _uring(_coefficient_ring(K), v)
    return PolynomialRing(R), UnivariatePolynomial(AA.gen(R))
end
polynomial_ring(K, v::AbstractString) = polynomial_ring(K, Symbol(v))

"""
    gens(R::PolynomialRing) -> Vector

The variables of the ring `R` as polynomials (one `UnivariatePolynomial` for a univariate
ring, `MultivariatePolynomial`s otherwise).
"""
gens(R::PolynomialRing) = R.backend isa AA.PolyRing ? [UnivariatePolynomial(AA.gen(R.backend))] :
                                                     [MultivariatePolynomial(g) for g in AA.gens(R.backend)]

function (R::PolynomialRing)(c)
    S = R.backend
    c isa AbstractAlcyonPolynomial && (c = c.p)
    x = S(c isa _Scalar ? _toring(AA.base_ring(S), c) : c)
    return S isa AA.PolyRing ? UnivariatePolynomial(x) : MultivariatePolynomial(x)
end

Base.show(io::IO, R::PolynomialRing) =
    print(io, "PolynomialRing(", base_ring(R), ", ", R.backend isa AA.PolyRing ? repr(symbols(R)[1]) : symbols(R), ")")

"""
    polyvar(s::Symbol; base = QQ) -> MultivariatePolynomial

The polynomial consisting of the single variable `s` (in the ring `base[s]`; by default the
rationals). Polynomials in different variables can be combined freely.
"""
polyvar(s::Symbol; base = Nemo.QQ) = MultivariatePolynomial(AA.gens(_mring(_coefficient_ring(base), [s]))[1])
polyvar(s::AbstractString; kw...) = polyvar(Symbol(s); kw...)
"""
    polyvars(:x, :y, ...; base = QQ) -> (x, y, ...)

Several variables at once, each by [`polyvar`](@ref): `x, y = polyvars(:x, :y)`.
"""
polyvars(ss::Symbol...; kw...) = map(s -> polyvar(s; kw...), ss)
