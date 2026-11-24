# The symbolic elements `Symbolic{D}` of alcyon.Arithmetic: elements of the domain `D` with
# symbols (parameters), and their arithmetic.
#
# Author: İsmail Tapan, his Polyhedral Omega implementation (https://github.com/ismltpn/POGA),
#         src/Value.jl (moved here from packages/LinearAlgebra/PolyhedralOmega/src/Value.jl),
#         where the type was called `Value`.
# alcyon integration notes (Zafeirakis Zafeirakopoulos) were folded into the changes below.
#
# Consolidation step 1 (reorganization by concept):
#  - Type piracy removed. The upstream implementation defined Base.+, -, *, /, // on Base's
#    Expr and Symbol, plus Base.isinteger(::Union{Symbol,Expr}) and Base.transpose(::Union{Symbol,Expr}). These
#    methods are gone. The arithmetic on the symbolic part is done by the internal helpers
#    `_add`, `_sub`, `_mul`, ... (expressions.jl), which build `Expr`s without extending Base on
#    Base types. Only methods with a symbolic argument extend Base.
#  - The helpers fold trivial cases (x + 0, x * 1, x * 0, 0 // x, number op number).
#  - `+`, `-`, ... of two values take the union of the free symbols of both (upstream took
#    `symbols(b)` of the value `b`, which is always empty).
#  - `substitute` returns a symbolic value; `evaluate` gives the number (upstream,
#    SubstituteUtils used `eval`).
#  - `hash` consistent with `==`, `zero`/`one` return symbolic values.
# 2026 (the owner's decisions, Zafeirakis Zafeirakopoulos): the module alcyon.Symbolic was
# dissolved; its `Value` (src/Symbolic/value.jl, moved here with git mv) merged with the domain
# tag `Symbolic{D}` (of alcyon.Algebra) into this type, the element type of the domain `D` with
# parameters: `Symbolic{ZZ}`, `Symbolic{QQ}`, ... Arithmetic is defined within one domain.

export Symbolic, AffineSymbolic, SymbolicExpression, issymbolic, substitute, affine_simplify, affine_form

# from İsmail Tapan's Polyhedral Omega implementation, src/Value.jl (`Value`)
"""
    Symbolic{D}
    Symbolic{D}(x)

An element of the domain `D` (`ZZ`, `QQ`, `RR`, `AA`, ... of `alcyon.Algebra`) with symbols
(parameters). An abstract type with two concrete subtypes:

* [`AffineSymbolic`](@ref)`{D}`: an affine function `c₁ t₁ + ⋯ + c_k t_k + c₀` of the parameters
  (exact rational coefficients, canonical: equal values are `==`); the numbers too;
* [`SymbolicExpression`](@ref)`{D}`: any other expression (a `Symbol` / `Expr` `val`, with its
  free symbols `free` and bound symbols `bound`).

`Symbolic{D}(x)` builds the affine one when `x` (a number, `Symbol`, `Expr` or symbolic value)
is affine, the expression one otherwise; arithmetic keeps affine results affine. Both have the
properties `val` (the number or expression), `free`, `bound`. Arithmetic (`+ - * / //`) and
numeric comparison are defined between elements of the same domain and with numbers, without
extending Base on `Expr`/`Symbol`; [`substitute`](@ref)`(v, s => x)` and `evaluate(v)` give a
symbolic value resp. a number, [`issymbolic`](@ref)`(v)` tells whether it still holds symbols;
[`affine_simplify`](@ref) and [`affine_form`](@ref) handle the affine values.

The type is also the coefficient domain of a linear system: `LinearSystem{Symbolic{ZZ},NN}` has
a right-hand side with parameters (Polyhedral Omega, `alcyon.LinearAlgebra.solve`), and the
exponent domain of polynomials with symbolic exponents: `Polynomial{QQ,AffineSymbolic{ZZ},V}`
(affine exponents, the case of Polyhedral Omega) or `Polynomial{QQ,Symbolic{ZZ},V}` (exponents
that are integer-valued polynomials in the parameters). The cones of Polyhedral Omega have
`Symbolic{QQ}` entries (the elimination divides).

The domain is a tag: the arithmetic does not check that the values stay in `D`.
`Symbolic{D}(v::Symbolic)` changes the domain of `v`.

(İsmail Tapan's `Value`, from his Polyhedral Omega implementation; `alcyon.Symbolic.Value`
until 2026, when it merged with the tag `Symbolic{D}`; the affine subtype in 2026.)

# Examples
```julia
using alcyon.Arithmetic: Symbolic, AffineSymbolic
using alcyon.Algebra: QQ
t = Symbolic{QQ}(:t)              # an AffineSymbolic{QQ}
v = (t - 3) // 2                  # Symbolic{QQ}(:(1//2 * t + -3//2)), affine
evaluate(substitute(v, :t => 5))  # 1//1
Symbolic{QQ}(:(t * t))            # a SymbolicExpression{QQ}
```
"""
abstract type Symbolic{D} end

"""
    SymbolicExpression{D}(val, free, bound)

A [`Symbolic`](@ref)`{D}` value that is not affine in its symbols: an expression `val` (a
`Symbol` or an `Expr`; a number only when bound symbols are attached) with its free symbols
`free` and bound symbols `bound`. Built by `Symbolic{D}(x)` for non-affine `x`.
"""
mutable struct SymbolicExpression{D} <: Symbolic{D}
    val::Union{Number,Expr,Symbol}
    free::Set{Base.Symbol}
    bound::Set{Base.Symbol}
end

"""
    AffineSymbolic{D}(coefficients, constant)
    AffineSymbolic{D}(x)

A [`Symbolic`](@ref)`{D}` value affine in its symbols: `Σ c_s s + c₀`, with `coefficients` the
sorted pairs `symbol => c_s` (no zero coefficient) and `constant` `c₀`, all `Rational{BigInt}`.
Canonical, so equal values are `==` and hash alike; numbers are affine values without symbols.
`AffineSymbolic{D}(x)` converts `x` (a number, `Symbol`, `Expr` or symbolic value) and throws
an `ArgumentError` if it is not affine. As the exponent domain of polynomials,
`AffineSymbolic{ZZ}` (integer coefficients: the integer-valued affine functions) is the case of
the generating functions of Polyhedral Omega with a symbolic right-hand side. (2026, Zafeirakis
Zafeirakopoulos)
"""
struct AffineSymbolic{D} <: Symbolic{D}
    coefficients::Vector{Pair{Symbol,Rational{BigInt}}}
    constant::Rational{BigInt}
    function AffineSymbolic{D}(coeffs::AbstractVector, c0) where {D}
        cs = Pair{Symbol,Rational{BigInt}}[s => Rational{BigInt}(a) for (s, a) in coeffs if !iszero(a)]
        sort!(cs; by = first)
        allunique(first.(cs)) || throw(ArgumentError("repeated symbols in an affine form"))
        return new{D}(cs, Rational{BigInt}(c0))
    end
end

# the affine form (Dict, constant) <-> AffineSymbolic
_from_affine(::Type{D}, (coeffs, c0)::Tuple) where {D} = AffineSymbolic{D}(collect(coeffs), c0)
_affine_tuple(a::AffineSymbolic) =
    (Dict{Symbol,Rational{BigInt}}(a.coefficients), a.constant)

# the expression of an affine value (the canonical form, as affine_simplify gave it before 2026)
function _affine_val(a::AffineSymbolic)
    terms = Any[]
    for (s, c) in getfield(a, :coefficients)
        push!(terms, isone(c) ? s : isone(-c) ? Expr(:call, :-, s) : Expr(:call, :*, _plain(c), s))
    end
    c0 = getfield(a, :constant)
    isempty(terms) && return _plain(c0)
    iszero(c0) || push!(terms, _plain(c0))
    return length(terms) == 1 ? terms[1] : Expr(:call, :+, terms...)
end

function Base.getproperty(a::AffineSymbolic, f::Symbol)
    f === :val && return _affine_val(a)
    f === :free && return Set{Symbol}(first.(getfield(a, :coefficients)))
    f === :bound && return Set{Symbol}()
    return getfield(a, f)
end
Base.propertynames(::AffineSymbolic) = (:coefficients, :constant, :val, :free, :bound)

# the value of an expression in the domain D: affine when possible
function _symbolic(::Type{D}, val, free, bound) where {D}
    if isempty(bound)
        f = _affine(val)
        f === nothing || return _from_affine(D, f)
        # a polynomial in the symbols: its canonical form (integer_valued.jl)
        q = _polyform(val)
        q === nothing || return _from_polyform(D, q)
    end
    val isa Number && isempty(bound) && return AffineSymbolic{D}(Pair{Symbol,Rational{BigInt}}[], val)
    return SymbolicExpression{D}(val, free, bound)
end

Symbolic{D}(a::Number) where {D} =
    a isa Union{Integer,Rational} ? AffineSymbolic{D}(Pair{Symbol,Rational{BigInt}}[], a) :
                                     SymbolicExpression{D}(a, Set{Symbol}(), Set{Symbol}())
Symbolic{D}(a::Expr) where {D} = _symbolic(D, a, symbols(a), Set{Symbol}())
Symbolic{D}(a::Symbol) where {D} = AffineSymbolic{D}([a => 1], 0)
Symbolic{D}(a::Symbolic{D}) where {D} = a
Symbolic{D}(a::AffineSymbolic{D}) where {D} = a
Symbolic{D}(a::SymbolicExpression{D}) where {D} = a
Symbolic{D}(a::AffineSymbolic) where {D} = AffineSymbolic{D}(a.coefficients, a.constant)   # another domain
Symbolic{D}(a::SymbolicExpression) where {D} = SymbolicExpression{D}(a.val, a.free, a.bound)
# the three fields of the former struct (val, free, bound): affine when possible
Symbolic{D}(val, free, bound) where {D} = _symbolic(D, val, Set{Symbol}(free), Set{Symbol}(bound))

AffineSymbolic{D}(a::AffineSymbolic{D}) where {D} = a
function AffineSymbolic{D}(x::Union{Number,Expr,Symbol,Symbolic}) where {D}
    v = Symbolic{D}(x)
    v isa AffineSymbolic || throw(ArgumentError("$(x isa Symbolic ? x.val : x) is not affine in its symbols"))
    return v
end
SymbolicExpression{D}(x::Union{Number,Expr,Symbol}) where {D} =
    SymbolicExpression{D}(x, x isa Number ? Set{Symbol}() : symbols(x), Set{Symbol}())

const _SymOrNumber = Union{Number,Expr,Symbol}
Base.convert(::Type{Symbolic{D}}, x::_SymOrNumber) where {D} = Symbolic{D}(x)
Base.convert(::Type{Symbolic{D}}, x::Symbolic) where {D} = Symbolic{D}(x)
Base.convert(::Type{AffineSymbolic{D}}, x::Union{_SymOrNumber,Symbolic}) where {D} = AffineSymbolic{D}(x)
Base.promote_rule(::Type{<:Symbolic{D}}, ::Type{<:Number}) where {D} = Symbolic{D}
Base.promote_rule(::Type{<:Symbolic{D}}, ::Type{<:Expr}) where {D} = Symbolic{D}
Base.promote_rule(::Type{<:Symbolic{D}}, ::Type{<:Symbol}) where {D} = Symbolic{D}

function Base.convert(::Type{Number}, x::Symbolic)
    v = x.val
    v isa Number || throw(ArgumentError("the symbolic value $(v) is not a number"))
    return v
end

Base.zero(::Type{<:Symbolic{D}}) where {D} = Symbolic{D}(0)
Base.one(::Type{<:Symbolic{D}}) where {D} = Symbolic{D}(1)
Base.zero(::Symbolic{D}) where {D} = Symbolic{D}(0)
Base.one(::Symbolic{D}) where {D} = Symbolic{D}(1)

# a symbolic value broadcasts like a scalar (upstream made it a 1-element iterable for this)
Base.length(x::Symbolic) = 1
Base.iterate(x::Symbolic, ::Nothing) = nothing
Base.iterate(x::Symbolic) = (x, nothing)
Base.broadcastable(x::Symbolic) = Ref(x)

# true only for a numeric integral value (a symbolic value is not an integer)
Base.isinteger(x::Symbolic) = (v = x.val; v isa Number && isinteger(v))
Base.Integer(x::Symbolic) = Integer(x.val)
Base.transpose(x::Symbolic) = x

"""
    issymbolic(v::Symbolic) -> Bool

Whether `v` still holds symbols (its value is not a number).
"""
issymbolic(x::SymbolicExpression) = !(x.val isa Number)
issymbolic(x::AffineSymbolic) = !isempty(getfield(x, :coefficients))

Base.:(==)(a::AffineSymbolic, b::AffineSymbolic) = a.coefficients == b.coefficients && a.constant == b.constant
Base.:(==)(b::Symbolic, a::Symbolic) = a.val == b.val
Base.:(==)(a::Symbolic, b::Any) = a.val == b
Base.:(==)(b::Any, a::Symbolic) = a.val == b
Base.hash(a::Symbolic, h::UInt) = hash(a.val, h)

_cmpval(x::Symbolic) = (v = x.val; v isa Number ? v : throw(ArgumentError("cannot compare the symbolic value $(v)")))
Base.isless(a::Symbolic, b::Symbolic) = isless(_cmpval(a), _cmpval(b))
Base.isless(a::Symbolic, b::Any) = isless(_cmpval(a), b)
Base.isless(a::Any, b::Symbolic) = isless(a, _cmpval(b))

_free(x::Symbolic) = x.free
_free(x::_Sym) = symbols(x)

for (op, f) in ((:+, :_add), (:-, :_sub), (:*, :_mul), (:/, :_div), (://, :_rdiv))
    @eval begin
        # from İsmail Tapan's Polyhedral Omega implementation, src/Value.jl (the results
        # normalized: affine when possible, 2026)
        Base.$op(a::Symbolic{D}, b::_Sym) where {D} = Symbolic{D}($f(a.val, b), union(a.free, _free(b)), a.bound)
        Base.$op(b::_Sym, a::Symbolic{D}) where {D} = Symbolic{D}($f(b, a.val), union(a.free, _free(b)), a.bound)
        # TODO (upstream): not sure about taking the union of bounds
        Base.$op(a::Symbolic{D}, b::Symbolic{D}) where {D} =
            Symbolic{D}($f(a.val, b.val), union(a.free, b.free), union(a.bound, b.bound))
    end
end
# the affine fast paths (exact, without building expressions)
Base.:+(a::AffineSymbolic{D}, b::AffineSymbolic{D}) where {D} = _from_affine(D, _affine_add(_affine_tuple(a), _affine_tuple(b)))
Base.:-(a::AffineSymbolic{D}, b::AffineSymbolic{D}) where {D} =
    _from_affine(D, _affine_add(_affine_tuple(a), _affine_scale(_affine_tuple(b), -1)))
Base.:+(a::AffineSymbolic{D}, b::Union{Integer,Rational}) where {D} = AffineSymbolic{D}(a.coefficients, a.constant + b)
Base.:+(b::Union{Integer,Rational}, a::AffineSymbolic) = a + b
Base.:-(a::AffineSymbolic{D}, b::Union{Integer,Rational}) where {D} = AffineSymbolic{D}(a.coefficients, a.constant - b)
Base.:-(b::Union{Integer,Rational}, a::AffineSymbolic) = -a + b
Base.:*(a::AffineSymbolic{D}, b::Union{Integer,Rational}) where {D} = _from_affine(D, _affine_scale(_affine_tuple(a), b))
Base.:*(b::Union{Integer,Rational}, a::AffineSymbolic) = a * b
Base.://(a::AffineSymbolic{D}, b::Union{Integer,Rational}) where {D} =
    iszero(b) ? throw(DivideError()) : _from_affine(D, _affine_scale(_affine_tuple(a), 1 // Rational{BigInt}(b)))
function Base.:*(a::AffineSymbolic{D}, b::AffineSymbolic{D}) where {D}
    issymbolic(a) || return b * a.constant
    issymbolic(b) || return a * b.constant
    return Symbolic{D}(_mul(a.val, b.val), union(a.free, b.free), Set{Symbol}())
end
function Base.://(a::AffineSymbolic{D}, b::AffineSymbolic{D}) where {D}
    issymbolic(b) || return a // b.constant
    return Symbolic{D}(_rdiv(a.val, b.val), union(a.free, b.free), Set{Symbol}())
end

Base.:-(s::AffineSymbolic{D}) where {D} = _from_affine(D, _affine_scale(_affine_tuple(s), -1))
Base.:-(s::SymbolicExpression{D}) where {D} = Symbolic{D}(_neg(s.val), s.free, s.bound)

Base.show(io::IO, v::Symbolic{D}) where {D} =
    print(io, "Symbolic{", D isa Type ? nameof(D) : D, "}(", repr(v.val), ")")

# ---------------------------------------------------------------------------------------------
# from İsmail Tapan's Polyhedral Omega implementation, src/Value.jl and src/SubstituteUtils.jl

"""
    substitute(v, s => x)
    substitute(v, subs)

`v` (a `Symbolic` value, an `Expr`, a `Symbol` or a number) with the symbol `s` replaced by
`x`, or every pair of `subs` (a Dict or a collection of pairs). For a `Symbolic` value the
result is a `Symbolic` value of the same domain (affine when possible); `evaluate` gives its
number once no symbol is left.
"""
function substitute(e::Symbolic{D}, subs) where {D}
    val = substitute(e.val, subs)
    return Symbolic{D}(val, val isa Number ? Set{Symbol}() : symbols(val), e.bound)
end

# the number a symbolic value stands for, once all its symbols are substituted
evaluate(v::Symbolic) = evaluate(v.val)

# ---------------------------------------------------------------------------------------------
# Affine normal form (2026, Zafeirakis Zafeirakopoulos): the apex entries of the parametric
# elimination of alcyon.Geometry (a symbolic right-hand side of Polyhedral Omega) are affine in
# the parameters; in this form, an entry that is constant becomes a number and equal entries
# are `==`.

const _AffineForm = Tuple{Dict{Symbol,Rational{BigInt}},Rational{BigInt}}

_affine_constant(c) = (Dict{Symbol,Rational{BigInt}}(), Rational{BigInt}(c))::_AffineForm
_isconstant((coeffs, _)::_AffineForm) = all(iszero, values(coeffs))
_affine_scale((coeffs, c0)::_AffineForm, c) =
    (Dict{Symbol,Rational{BigInt}}(s => c * a for (s, a) in coeffs), c * c0)::_AffineForm
function _affine_add((c1, k1)::_AffineForm, (c2, k2)::_AffineForm)
    coeffs = copy(c1)
    for (s, a) in c2
        coeffs[s] = get(coeffs, s, zero(Rational{BigInt})) + a
    end
    return (coeffs, k1 + k2)::_AffineForm
end

# the affine form `(coefficients, constant)` of an expression built from integers, rationals,
# symbols, `+`, `-`, `*` (at most one non-constant factor) and `/`, `//` by a non-zero
# constant; `nothing` for any other expression
_affine(e) = nothing
_affine(e::Union{Integer,Rational}) = _affine_constant(e)
_affine(e::Symbol) = (Dict{Symbol,Rational{BigInt}}(e => 1), zero(Rational{BigInt}))::_AffineForm
function _affine(e::Expr)
    e.head isa Symbol && e.head !== :call && isempty(e.args) && return _affine(e.head)  # Expr(:α)
    (e.head === :call && length(e.args) >= 2) || return nothing
    op = e.args[1]
    fs = [_affine(a) for a in e.args[2:end]]
    any(isnothing, fs) && return nothing
    if op === :+
        return reduce(_affine_add, fs; init = _affine_constant(0))
    elseif op === :- && length(fs) == 1
        return _affine_scale(fs[1], -1)
    elseif op === :- && length(fs) == 2
        return _affine_add(fs[1], _affine_scale(fs[2], -1))
    elseif op === :*
        r = _affine_constant(1)
        for f in fs
            if _isconstant(r)
                r = _affine_scale(f, r[2])
            elseif _isconstant(f)
                r = _affine_scale(r, f[2])
            else
                return nothing
            end
        end
        return r
    elseif op in (:/, ://) && length(fs) == 2 && _isconstant(fs[2]) && !iszero(fs[2][2])
        return _affine_scale(fs[1], 1 // fs[2][2])
    end
    return nothing
end

_small(x::Integer) = typemin(Int) <= x <= typemax(Int) ? Int(x) : x
_plain(c::Rational) = isone(denominator(c)) ? _small(numerator(c)) :
    (n = _small(numerator(c)); d = _small(denominator(c)); n isa Int && d isa Int ? n // d : c)

"""
    affine_simplify(v::Symbolic) -> Symbolic

`v` in a canonical form when it is affine in its symbols (built from integers, rationals,
symbols, `+`, `-`, `*` by constants and `/`, `//` by non-zero constants):
`c₁*s₁ + ⋯ + c_k*s_k + c₀` with the symbols sorted and the zero terms dropped, and a numeric
value when no symbol is left (e.g. for `t - t`). Equal affine values get equal (`==`)
canonical forms. Other values are returned unchanged. Used by the parametric elimination of
`alcyon.Geometry` (a symbolic right-hand side of Polyhedral Omega). (2026, Zafeirakis
Zafeirakopoulos)
"""
affine_simplify(v::AffineSymbolic) = v
function affine_simplify(v::SymbolicExpression{D}) where {D}
    isempty(v.bound) || return v
    f = _affine(v.val)
    return f === nothing ? v : _from_affine(D, f)
end

"""
    affine_form(e) -> (coefficients, constant) or nothing

The affine form of `e` (a `Symbolic` value, `Symbol`, `Expr` or number) in its symbols: a Dict
`symbol => coefficient` (without zero coefficients) and the constant, as `Rational{BigInt}`s;
`nothing` when `e` is not affine (see [`affine_simplify`](@ref) for the expressions
understood). Used by `alcyon.Geometry` to turn the guards of the parametric elimination into a
linear system. (2026, Zafeirakis Zafeirakopoulos)
"""
affine_form(e::AffineSymbolic) = (Dict{Symbol,Rational{BigInt}}(e.coefficients), e.constant)
function affine_form(e)
    f = _affine(e isa Symbolic ? e.val : e)
    f === nothing && return nothing
    coeffs, c = f
    return (filter(p -> !iszero(p.second), coeffs), c)
end

# ---------------------------------------------------------------------------------------------
# Symbolic exponents and coefficients of the sparse polynomials of alcyon.Algebra.Polynomials
# (Polynomial{C,Symbolic{ZZ},V}, rational functions of them; 2026, Zafeirakis Zafeirakopoulos).
# The polynomials are loaded before this module, so they leave these hooks to it.

const _SparsePolynomial = Polynomials.SparsePolynomial
const _RationalFunction = Polynomials.RationalFunction

Polynomials._canonical_exponent(x::Symbolic) = polynomial_simplify(x)
Polynomials._numeric(x::Symbolic) = convert(Number, affine_simplify(x))
Polynomials._iszero_coefficient(c::Symbolic) = (v = affine_simplify(c); !issymbolic(v) && iszero(v.val))
Polynomials._show_exponent(k::Symbolic) = string(k.val)

"""
    issymbolic(p::SparsePolynomial)

Whether an exponent or a coefficient of the polynomial `p` still holds symbols.
"""
issymbolic(p::_SparsePolynomial) = Polynomials._has_symbols(p)

_substitute_entry(x::Symbolic, subs) = substitute(x, subs)
_substitute_entry(x, subs) = x

"""
    substitute(p::SparsePolynomial, subs)
    substitute(r::RationalFunction, subs)

`p` (or the numerator and the denominator of `r`) with the parameters of its coefficients and
exponents substituted (`subs` a pair or a Dict, as for a `Symbolic` value): a polynomial of the
same type. Once no symbol is left, `UnivariatePolynomial(p)` / `MultivariatePolynomial(p)`
convert it to a Nemo-backed polynomial and `p(x...)` evaluates it.
"""
substitute(p::_SparsePolynomial{C,E,V}, subs) where {C,E,V} =
    _SparsePolynomial{C,E,V}(p.vars, [_substitute_entry(c, subs) => [_substitute_entry(k, subs) for k in e]
                                      for (c, e) in p.terms])
substitute(p::Polynomials.Polynomial, subs) = p              # no parameters (Nemo-backed)
substitute(r::_RationalFunction, subs) = substitute(r.num, subs) // substitute(r.den, subs)

# symbolic coefficients times a polynomial with symbolic coefficients
Base.:*(c::Symbolic, p::_SparsePolynomial{C,E,V}) where {C,E,V} =
    _SparsePolynomial{C,E,V}(p.vars, [c * k => e for (k, e) in p.terms])
Base.:*(p::_SparsePolynomial, c::Symbolic) = c * p
Base.:+(p::_SparsePolynomial, c::Symbolic) = p + Polynomials._constant_like(p, c)
Base.:+(c::Symbolic, p::_SparsePolynomial) = p + c

# the affine parts of a symbolic exponent, for the simplification of rational functions with
# symbolic exponents (Polynomials.simplify: the powers v^t become new variables)
function Polynomials._exponent_parts(k::Symbolic)
    f = affine_form(k)
    f === nothing && return nothing
    coeffs, c = f
    (isinteger(c) && all(isinteger, values(coeffs))) || return nothing
    return (Int(c), Dict{Symbol,Int}(s => Int(a) for (s, a) in coeffs))
end
Polynomials._exponent_from_parts(::Type{X}, c0::Integer, d::Dict) where {D,X<:Symbolic{D}} =
    X(AffineSymbolic{D}(collect(d), c0))
