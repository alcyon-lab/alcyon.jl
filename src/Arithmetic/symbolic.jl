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

export Symbolic, issymbolic, substitute, affine_simplify, affine_form

# from İsmail Tapan's Polyhedral Omega implementation, src/Value.jl (`Value`)
"""
    Symbolic{D}(x)

An element of the domain `D` (`ZZ`, `QQ`, `RR`, `AA`, ... of `alcyon.Algebra`) with symbols
(parameters): a number, a `Symbol` or an `Expr` (`val`), with its free symbols (`free`) and
bound symbols (`bound`). Arithmetic (`+ - * / //`) and numeric comparison are defined between
elements of the same domain and with numbers, without extending Base on `Expr`/`Symbol`;
[`substitute`](@ref)`(v, s => x)` and `evaluate(v)` give a symbolic value resp. a number,
[`issymbolic`](@ref)`(v)` tells whether it still holds symbols; [`affine_simplify`](@ref) and
[`affine_form`](@ref) handle the affine values. The type is also the coefficient domain of a
linear system: `LinearSystem{Symbolic{ZZ},NN}` has a right-hand side with parameters
(Polyhedral Omega, `alcyon.LinearAlgebra.solve`). The cones of Polyhedral Omega have
`Symbolic{QQ}` entries (the elimination divides).

The domain is a tag: the arithmetic does not check that the values stay in `D`.
`Symbolic{D}(v::Symbolic)` changes the domain of `v`.

(İsmail Tapan's `Value`, from his Polyhedral Omega implementation; `alcyon.Symbolic.Value`
until 2026, when it merged with the tag `Symbolic{D}`.)

# Examples
```julia
using alcyon.Arithmetic: Symbolic
using alcyon.Algebra: QQ
t = Symbolic{QQ}(:t)
v = (t - 3) // 2                 # Symbolic{QQ}(:((t - 3) // 2))
evaluate(substitute(v, :t => 5)) # 1//1
```
"""
mutable struct Symbolic{D}
    val::Union{Number,Expr,Symbol}
    free::Set{Base.Symbol}
    bound::Set{Base.Symbol}
end

Symbolic{D}(a::Number) where {D} = Symbolic{D}(a, Set{Symbol}(), Set{Symbol}())
Symbolic{D}(a::Expr) where {D} = Symbolic{D}(a, symbols(a), Set{Symbol}())
Symbolic{D}(a::Symbol) where {D} = Symbolic{D}(a, Set{Symbol}([a]), Set{Symbol}())
Symbolic{D}(a::Symbolic{D}) where {D} = a
Symbolic{D}(a::Symbolic) where {D} = Symbolic{D}(a.val, a.free, a.bound)   # another domain

const _SymOrNumber = Union{Number,Expr,Symbol}
Base.convert(::Type{Symbolic{D}}, x::_SymOrNumber) where {D} = Symbolic{D}(x)
Base.convert(::Type{Symbolic{D}}, x::Symbolic) where {D} = Symbolic{D}(x)
Base.promote_rule(::Type{Symbolic{D}}, ::Type{<:Number}) where {D} = Symbolic{D}
Base.promote_rule(::Type{Symbolic{D}}, ::Type{<:Expr}) where {D} = Symbolic{D}
Base.promote_rule(::Type{Symbolic{D}}, ::Type{<:Symbol}) where {D} = Symbolic{D}

function Base.convert(::Type{Number}, x::Symbolic)
    x.val isa Number || throw(ArgumentError("the symbolic value $(x.val) is not a number"))
    return x.val
end

Base.zero(::Type{Symbolic{D}}) where {D} = Symbolic{D}(0)
Base.one(::Type{Symbolic{D}}) where {D} = Symbolic{D}(1)
Base.zero(::Symbolic{D}) where {D} = Symbolic{D}(0)
Base.one(::Symbolic{D}) where {D} = Symbolic{D}(1)

# a symbolic value broadcasts like a scalar (upstream made it a 1-element iterable for this)
Base.length(x::Symbolic) = 1
Base.iterate(x::Symbolic, ::Nothing) = nothing
Base.iterate(x::Symbolic) = (x, nothing)
Base.broadcastable(x::Symbolic) = Ref(x)

# true only for a numeric integral value (a symbolic value is not an integer)
Base.isinteger(x::Symbolic) = x.val isa Number && isinteger(x.val)
Base.Integer(x::Symbolic) = Integer(x.val)
Base.transpose(x::Symbolic) = x

"""
    issymbolic(v::Symbolic) -> Bool

Whether `v` still holds symbols (its value is not a number).
"""
issymbolic(x::Symbolic) = !(x.val isa Number)

Base.:(==)(b::Symbolic, a::Symbolic) = a.val == b.val
Base.:(==)(a::Symbolic, b::Any) = a.val == b
Base.:(==)(b::Any, a::Symbolic) = a.val == b
Base.hash(a::Symbolic, h::UInt) = hash(a.val, h)

_cmpval(x::Symbolic) = x.val isa Number ? x.val :
    throw(ArgumentError("cannot compare the symbolic value $(x.val)"))
Base.isless(a::Symbolic, b::Symbolic) = isless(_cmpval(a), _cmpval(b))
Base.isless(a::Symbolic, b::Any) = isless(_cmpval(a), b)
Base.isless(a::Any, b::Symbolic) = isless(a, _cmpval(b))

_free(x::Symbolic) = x.free
_free(x::_Sym) = symbols(x)

for (op, f) in ((:+, :_add), (:-, :_sub), (:*, :_mul), (:/, :_div), (://, :_rdiv))
    @eval begin
        # from İsmail Tapan's Polyhedral Omega implementation, src/Value.jl
        Base.$op(a::Symbolic{D}, b::_Sym) where {D} = Symbolic{D}($f(a.val, b), union(a.free, _free(b)), a.bound)
        Base.$op(b::_Sym, a::Symbolic{D}) where {D} = Symbolic{D}($f(b, a.val), union(a.free, _free(b)), a.bound)
        # TODO (upstream): not sure about taking the union of bounds
        Base.$op(a::Symbolic{D}, b::Symbolic{D}) where {D} =
            Symbolic{D}($f(a.val, b.val), union(a.free, b.free), union(a.bound, b.bound))
    end
end

Base.:-(s::Symbolic{D}) where {D} = Symbolic{D}(_neg(s.val), s.free, s.bound)

Base.show(io::IO, v::Symbolic{D}) where {D} =
    print(io, "Symbolic{", D isa Type ? nameof(D) : D, "}(", repr(v.val), ")")

# ---------------------------------------------------------------------------------------------
# from İsmail Tapan's Polyhedral Omega implementation, src/Value.jl and src/SubstituteUtils.jl

"""
    substitute(v, s => x)
    substitute(v, subs)

`v` (a `Symbolic` value, an `Expr`, a `Symbol` or a number) with the symbol `s` replaced by
`x`, or every pair of `subs` (a Dict or a collection of pairs). For a `Symbolic` value the
result is a `Symbolic` value of the same domain; `evaluate` gives its number once no symbol is
left.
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
function affine_simplify(v::Symbolic{D}) where {D}
    f = _affine(v.val)
    f === nothing && return v
    coeffs, c0 = f
    terms = Any[]
    for s in sort!(collect(keys(coeffs)))
        c = coeffs[s]
        iszero(c) && continue
        push!(terms, isone(c) ? s : isone(-c) ? Expr(:call, :-, s) : Expr(:call, :*, _plain(c), s))
    end
    isempty(terms) && return Symbolic{D}(_plain(c0), Set{Symbol}(), v.bound)
    iszero(c0) || push!(terms, _plain(c0))
    val = length(terms) == 1 ? terms[1] : Expr(:call, :+, terms...)
    return Symbolic{D}(val, symbols(val), v.bound)
end

"""
    affine_form(e) -> (coefficients, constant) or nothing

The affine form of `e` (a `Symbolic` value, `Symbol`, `Expr` or number) in its symbols: a Dict
`symbol => coefficient` (without zero coefficients) and the constant, as `Rational{BigInt}`s;
`nothing` when `e` is not affine (see [`affine_simplify`](@ref) for the expressions
understood). Used by `alcyon.Geometry` to turn the guards of the parametric elimination into a
linear system. (2026, Zafeirakis Zafeirakopoulos)
"""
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

Polynomials._canonical_exponent(x::Symbolic) = affine_simplify(x)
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
Polynomials._exponent_from_parts(::Type{Symbolic{D}}, c0::Integer, d::Dict) where {D} =
    affine_simplify(Symbolic{D}(Expr(:call, :+, c0, (Expr(:call, :*, a, t) for (t, a) in d)...)))
