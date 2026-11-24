# Expression utilities of alcyon.Arithmetic (alcyon.Symbolic until 2026, when that module was
# dissolved: src/Symbolic/expressions.jl, moved here with git mv): the expressions of the
# symbolic values `Symbolic{D}` (symbolic.jl).
#
# Authors / provenance:
#  - Gizem Sungu (gizemsungu), `gizem` branch of alcyon-lab/alcyon.jl, 2021: src/Types.jl
#    (isIndex, isOperation, getIndices, getOperations, getSymbols, getExpressions). The
#    `module Types` wrapper was dropped; the functions lived in alcyon.Symbolic, since 2026 in
#    alcyon.Arithmetic.
#  - İsmail Tapan, his Polyhedral Omega implementation (https://github.com/ismltpn/POGA),
#    src/Value.jl: `symbols`,
#    `substitute`.
#  - Consolidation step 1: `evaluate` (replaces the upstream `eval` of substituted
#    expressions), and the arithmetic on expressions `_add`, `_sub`, `_mul`, `_div`, `_rdiv`,
#    `_neg` (replacing the upstream Base methods on Expr/Symbol; in value.jl until the
#    concept-placement pass, 2026).

using MacroTools

# from gizem (Gizem Sungu), src/Types.jl
function isIndex(symbol::Symbol)
    symbol_str = string(symbol)
    if match(r"^[a-z]*$", symbol_str) != nothing
        return true
    end
    return false
end


# from gizem (Gizem Sungu), src/Types.jl
function isOperation(symbol::Symbol)
    operations = ["+", "-", ">=", "<=", "==", "*", "&", "%"]
    if string(symbol) in operations
        return true
    end
    return false
end




#=======================================================================#

# from gizem (Gizem Sungu), src/Types.jl
# (consolidation step 1: removed a debugging println of every index found)
function getIndices(expr::Expr)
    indices = Array{Symbol,1}(undef,0)
    for arg in expr.args
        if arg isa Symbol
            if isIndex(arg)
                push!(indices, arg)
            end
        elseif arg isa Expr
            indices = getIndices(arg, indices)
        end
    end
    return indices
end


function getIndices(expr::Expr, indices::Array{Symbol})
    for arg in expr.args
        if arg isa Symbol
            if isIndex(arg)
                push!(indices, arg)
            end
        elseif arg isa Expr
            indices = getIndices(arg, indices)
        end
    end
    return indices
end


function getIndices(symbols::Array{Symbol})
    indices = Array{Symbol,1}(undef,0)
    for symbol in symbols
        if isIndex(symbol)
            push!(indices, symbol)
        end
    end
    return indices
end

#=======================================================================#

# from gizem (Gizem Sungu), src/Types.jl
function getOperations(expr::Expr)
    operations = Array{Symbol,1}(undef,0)
    for arg in expr.args
        if arg isa Symbol
            if isOperation(arg)
                push!(operations, arg)
            end
        elseif arg isa Expr
            operations = getOperations(arg, operations)
        end
    end
    return operations
end

# consolidation step 1: fixed, the loop body used the undefined name `arg`
function getOperations(symbols::Array{Symbol})
    operations = Array{Symbol,1}(undef,0)
    for symbol in symbols
        if isOperation(symbol)
            push!(operations, symbol)
        end
    end
    return operations
end

function getOperations(expr::Expr, operations::Array{Symbol})
    for arg in expr.args
        if arg isa Symbol
            if isOperation(arg)
                push!(operations, arg)
            end
        elseif arg isa Expr
            operations = getOperations(arg, operations)
        end
    end
    return operations
end


#=======================================================================#

# from gizem (Gizem Sungu), src/Types.jl
# All symbols of an expression, operators included, in order, with repetitions
# (compare `symbols` below: the set of variables only).
function getSymbols(expr::Expr)
    symbols = Array{Symbol,1}(undef,0)
    for arg in expr.args
        if arg isa Symbol
            push!(symbols, arg)
        elseif arg isa Expr
            symbols = getSymbols(arg, symbols)
        end
    end
    return symbols
end

function getSymbols(expr::Expr, symbols::Array{Symbol})
    for arg in expr.args
        if arg isa Symbol
            push!(symbols, arg)
        elseif arg isa Expr
            symbols = getSymbols(arg, symbols)
        end
    end
    return symbols
end

#==========================================================================#

# from gizem (Gizem Sungu), src/Types.jl
# The leaf sub-expressions (expressions without sub-expressions).
# consolidation step 1: the 1-argument method now delegates to the 2-argument one, so that a
# leaf expression yields [expr] (it used to yield an empty list).
function getExpressions(expr::Expr)
    return getExpressions(expr, Array{Expr,1}(undef,0))
end

function getExpressions(expr::Expr, expressions::Array{Expr})
    noExpr = true
    for arg in expr.args
        if arg isa Expr
            noExpr = false
            expressions = getExpressions(arg, expressions)
        end
    end
    if noExpr
        push!(expressions, expr)
    end
    return expressions
end

#==========================================================================#

# from İsmail Tapan's Polyhedral Omega implementation, src/Value.jl
# updated form of
# https://discourse.julialang.org/t/get-a-symbol-vector-of-all-variable-names-in-an-expr/39391/3
# The set of variable symbols of an expression (function names in calls are skipped). An
# `Expr` with a symbol head and no arguments, e.g. `Expr(:α)`, counts as the symbol `:α`.
function symbols(ex::Union{Symbol,Expr,Number})
    list = Symbol[]
    function walk!(ex)
        if ex isa Symbol
            push!(list, ex)
        elseif ex isa Expr
            if ex.head == :call
                for arg in ex.args[2:end]
                    walk!(arg)
                end
            elseif ex.head isa Symbol && isempty(ex.args)
                push!(list, ex.head)
            end
        end
    end
    walk!(ex)
    return Set{Symbol}(list)
end

# from İsmail Tapan's Polyhedral Omega implementation, src/Value.jl: substitute `pair.first => pair.second` in an expression
function substitute(e::Symbol, pair::Pair)
    # consolidation step 1: fixed, a symbol other than pair.first used to give `nothing`
    return e == pair.first ? pair.second : e
end

function substitute(e::Number, pair::Pair)
    return e
end

function substitute(e::Expr, pair::Pair)
    MacroTools.postwalk(e) do s
        if s == pair.first
            return pair.second
        elseif s isa Expr && s.head isa Symbol && isempty(s.args) && s.head == pair.first
            return pair.second
        else
            return s
        end
    end
end

# substitute all pairs of a dictionary (or any collection of pairs)
# (`symbols` and `evaluate` are methods of the generic functions of alcyon.Algebra.Polynomials,
# 2026: the variables of a polynomial, the value of a polynomial or of an expression)
function substitute(e::Union{Number,Symbol,Expr}, subs)
    for pair in subs
        e = substitute(e, pair)
    end
    return e
end

# consolidation step 1: numeric evaluation of an expression whose symbols were all substituted.
# The upstream implementation used `eval` for this; this evaluator only knows arithmetic, so no code is executed.
const _ARITHMETIC = Dict{Symbol,Function}(:+ => +, :- => -, :* => *, :/ => /, :// => //, :^ => ^)

evaluate(x::Number) = x
evaluate(x::Symbol) = throw(ArgumentError("cannot evaluate: free symbol $(x)"))
function evaluate(ex::Expr)
    if ex.head == :call && haskey(_ARITHMETIC, ex.args[1])
        return _ARITHMETIC[ex.args[1]](map(evaluate, ex.args[2:end])...)
    elseif ex.head isa Symbol && isempty(ex.args)
        throw(ArgumentError("cannot evaluate: free symbol $(ex.head)"))
    end
    throw(ArgumentError("cannot evaluate expression $(ex)"))
end

# ---------------------------------------------------------------------------------------------
# Arithmetic on expressions: the builders of the call Exprs that `evaluate` interprets.
# From src/Symbolic/value.jl (concept-placement pass, 2026), original author Zafeirakis
# Zafeirakopoulos (consolidation step 1), replacing the methods of İsmail Tapan's
# Polyhedral Omega implementation.
# Arithmetic on the symbolic part (numbers, Symbols, Exprs) without extending Base on Base
# types (consolidation step 1; replaces its Base.:+(::Expr, ::Number) etc.).

_iszero(x) = x isa Number && iszero(x)
_isone(x) = x isa Number && isone(x)

_neg(a::Number) = -a
_neg(a::Union{Symbol,Expr}) = Expr(:call, :-, a)

function _add(a::Union{Number,Symbol,Expr}, b::Union{Number,Symbol,Expr})
    a isa Number && b isa Number && return a + b
    _iszero(a) && return b
    _iszero(b) && return a
    return Expr(:call, :+, a, b)
end
function _sub(a::Union{Number,Symbol,Expr}, b::Union{Number,Symbol,Expr})
    a isa Number && b isa Number && return a - b
    _iszero(b) && return a
    _iszero(a) && return _neg(b)
    return Expr(:call, :-, a, b)
end
function _mul(a::Union{Number,Symbol,Expr}, b::Union{Number,Symbol,Expr})
    a isa Number && b isa Number && return a * b
    _iszero(a) && return a
    _iszero(b) && return b
    _isone(a) && return b
    _isone(b) && return a
    return Expr(:call, :*, a, b)
end
function _div(a::Union{Number,Symbol,Expr}, b::Union{Number,Symbol,Expr})
    a isa Number && b isa Number && return a / b
    _isone(b) && return a
    return Expr(:call, :/, a, b)
end
function _rdiv(a::Union{Number,Symbol,Expr}, b::Union{Number,Symbol,Expr})
    a isa Number && b isa Number && return a // b
    _isone(b) && return a
    _iszero(a) && return a
    return Expr(:call, ://, a, b)
end
