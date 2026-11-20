# Symbolic scalar `Value` of alcyon.Symbolic.
#
# Author: İsmail Tapan, POGA (https://github.com/ismltpn/POGA, MIT License),
#         src/Value.jl (moved here from packages/LinearAlgebra/PolyhedralOmega/src/Value.jl).
# alcyon integration notes (Zafeirakis Zafeirakopoulos) were folded into the changes below.
#
# Consolidation step 1 (reorganization by concept):
#  - Type piracy removed. POGA defined Base.+, -, *, /, // on Base's Expr and Symbol, plus
#    Base.isinteger(::Union{Symbol,Expr}) and Base.transpose(::Union{Symbol,Expr}). These
#    methods are gone. The arithmetic on the symbolic part of a Value is done by the internal
#    helpers `_add`, `_sub`, `_mul`, ... below, which build `Expr`s without extending Base on
#    Base types. Only methods with a `Value` argument extend Base.
#  - The helpers fold trivial cases (x + 0, x * 1, x * 0, 0 // x, number op number).
#  - `+`, `-`, ... of two Values now take the union of the free symbols of both (POGA took
#    `symbols(b)` of the Value `b`, which is always empty).
#  - `substitute(::Value, ...)` returns a Value; `evaluate(::Value)` gives the number
#    (POGA's SubstituteUtils used `eval`).
#  - `hash` consistent with `==`, `zero`/`one` return Values.

export Value

# from POGA (İsmail Tapan), src/Value.jl
"""
    Value(x)

A symbolic scalar: a number, a `Symbol` or an `Expr` (`val`) with its free symbols (`free`) and
bound symbols (`bound`). Arithmetic (`+ - * / //`, powers) and numeric comparison are defined
between `Value`s and with numbers, without extending Base on `Expr`/`Symbol`;
`substitute(v, s => x)` and `evaluate(v)` give a `Value` resp. a number, `issymbolic(v)` tells
whether it still holds symbols. Used e.g. for the symbolic apex of a `PolyhedralCone`
(İsmail Tapan, POGA).
"""
mutable struct Value
    val::Union{Number,Expr,Symbol}
    free::Set{Base.Symbol}
    bound::Set{Base.Symbol}
end

function Value(a::T) where {T<:Number}
    return Value(a, Set{Symbol}([]), Set{Symbol}([]))
end

function Value(a::Expr)
    return Value(a, symbols(a), Set{Symbol}([]))
end

function Value(a::Symbol)
    return Value(a, Set{Symbol}([a]), Set{Symbol}([]))
end

Value(a::Value) = a

Base.convert(::Type{Value}, x::Number) = Value(x)
Base.convert(::Type{Value}, x::Expr) = Value(x)
Base.convert(::Type{Value}, x::Symbol) = Value(x)
Base.promote_rule(::Type{Value}, ::Type{<:Number}) = Value
Base.promote_rule(::Type{Value}, ::Type{<:Expr}) = Value
Base.promote_rule(::Type{Value}, ::Type{<:Symbol}) = Value

function Base.convert(::Type{Number}, x::Value)
    if isa(x.val, Number)
        return x.val
    else
        throw(error("Value is not a number"))
    end
end

Base.zero(::Type{Value}) = Value(0)
Base.one(::Type{Value}) = Value(1)
Base.zero(::Value) = Value(0)
Base.one(::Value) = Value(1)

# A Value broadcasts like a scalar (POGA made it a 1-element iterable for this)
function Base.length(x::Value)
    return 1
end

function Base.iterate(x::Value, nothing)
    return nothing
end

function Base.iterate(x::Value)
    return (x, nothing)
end

# true only for a numeric integral value (a symbolic value is not an integer)
function Base.isinteger(x::Value)
    return x.val isa Number && isinteger(x.val)
end

function Base.Integer(x::Value)
    return Integer(x.val)
end

function Base.transpose(x::Value)
    return x
end

issymbolic(x::Value) = !(x.val isa Number)

function Base.:(==)(b::Value, a::Value)
    return a.val == b.val
end
function Base.:(==)(a::Value, b::Any)
    return a.val == b
end
function Base.:(==)(b::Any, a::Value)
    return a.val == b
end
Base.hash(a::Value, h::UInt) = hash(a.val, h)

_cmpval(x::Value) = x.val isa Number ? x.val :
    throw(ArgumentError("cannot compare the symbolic value $(x.val)"))
function Base.isless(a::Value, b::Value)
    return isless(_cmpval(a), _cmpval(b))
end
function Base.isless(a::Value, b::Any)
    return isless(_cmpval(a), b)
end
function Base.isless(a::Any, b::Value)
    return isless(a, _cmpval(b))
end

# ---------------------------------------------------------------------------------------------
# Arithmetic on the symbolic part (numbers, Symbols, Exprs) without extending Base on Base
# types (consolidation step 1; replaces POGA's Base.:+(::Expr, ::Number) etc.).
const _Sym = Union{Number,Symbol,Expr}

_iszero(x) = x isa Number && iszero(x)
_isone(x) = x isa Number && isone(x)

_neg(a::Number) = -a
_neg(a::Union{Symbol,Expr}) = Expr(:call, :-, a)

function _add(a::_Sym, b::_Sym)
    a isa Number && b isa Number && return a + b
    _iszero(a) && return b
    _iszero(b) && return a
    return Expr(:call, :+, a, b)
end
function _sub(a::_Sym, b::_Sym)
    a isa Number && b isa Number && return a - b
    _iszero(b) && return a
    _iszero(a) && return _neg(b)
    return Expr(:call, :-, a, b)
end
function _mul(a::_Sym, b::_Sym)
    a isa Number && b isa Number && return a * b
    _iszero(a) && return a
    _iszero(b) && return b
    _isone(a) && return b
    _isone(b) && return a
    return Expr(:call, :*, a, b)
end
function _div(a::_Sym, b::_Sym)
    a isa Number && b isa Number && return a / b
    _isone(b) && return a
    return Expr(:call, :/, a, b)
end
function _rdiv(a::_Sym, b::_Sym)
    a isa Number && b isa Number && return a // b
    _isone(b) && return a
    _iszero(a) && return a
    return Expr(:call, ://, a, b)
end

_free(x::Value) = x.free
_free(x::_Sym) = symbols(x)

for (op, f) in ((:+, :_add), (:-, :_sub), (:*, :_mul), (:/, :_div), (://, :_rdiv))
    @eval begin
        # from POGA (İsmail Tapan), src/Value.jl
        Base.$op(a::Value, b::_Sym)::Value = Value($f(a.val, b), union(a.free, _free(b)), a.bound)
        Base.$op(b::_Sym, a::Value)::Value = Value($f(b, a.val), union(a.free, _free(b)), a.bound)
        # TODO (POGA): not sure about taking the union of bounds
        Base.$op(a::Value, b::Value)::Value = Value($f(a.val, b.val), union(a.free, b.free), union(a.bound, b.bound))
    end
end

function Base.:-(s::Value)::Value
    return Value(_neg(s.val), s.free, s.bound)
end

Base.show(io::IO, v::Value) = print(io, "Value(", repr(v.val), ")")

# ---------------------------------------------------------------------------------------------
# from POGA (İsmail Tapan), src/Value.jl and src/SubstituteUtils.jl

# substitute `pair.first => pair.second` (or every pair of a dictionary) in a Value
function substitute(e::Value, subs)
    val = substitute(e.val, subs)
    return Value(val, val isa Number ? Set{Symbol}() : symbols(val), e.bound)
end

# the number a Value stands for, once all its symbols are substituted
evaluate(v::Value) = evaluate(v.val)
