export AbstractLinearSystem
export LinearSystem
export NumberOrExpr

"""
 ```julia
 abstract type LinearSystem 
```
*** The abstract type of all linear systems. ***
"""
abstract type AbstractLinearSystem end


#mutable struct LinearSystem{coefficientDomain<:AlgebraicStructure, solutionDomain<:AlgebraicStructure}
struct LinearSystem{coefficientDomain,solutionDomain} <: AbstractLinearSystem
    A::Matrix{coefficientDomain}
    b::Vector{coefficientDomain}
    e::Vector{Bool}
end

function LinearSystem{coefficientDomain,solutionDomain}(A, b, e) where {coefficientDomain<:AbstractRing,solutionDomain<:AbstractMonoid}
    # For example, integer coefficients, non-negative integer solutions
    return new(A, b, e)
end

# Linear Diophantine System
function LinearSystem{ZZ,NN}(A, b, e)
    return new(A, b, e)
end

NumberOrExpr = Union{Number,Expr}
Base.zero(::Type{NumberOrExpr}) = zero(Number)
Base.one(::Type{NumberOrExpr}) = one(Number)

function Base.:-(ex::Expr)::Expr
    return :(-$ex)
end

function Base.:+(ex::Expr, n::Number)::Expr
    return :($ex + $n)
end

function Base.:-(ex::Expr, n::Number)::Expr
    return :($ex - $n)
end

function Base.:*(ex::Expr, n::Number)::Expr
    return :($ex * $n)
end

function Base.:/(ex::Expr, n::Number)::Expr
    return :($ex / $n)
end

function Base.://(ex::Expr, n::Number)::Expr
    return :($ex // $n)
end

function Base.:+(ex1::Expr, ex2::Expr)::Expr
    return :($ex1 + $ex2)
end

function Base.:-(ex1::Expr, ex2::Expr)::Expr
    return :($ex1 - $ex2)
end

function Base.:*(ex1::Expr, ex2::Expr)::Expr
    return :($ex1 * $ex2)
end

function Base.:/(ex1::Expr, ex2::Expr)::Expr
    return :($ex1 / $ex2)
end

function Base.://(ex1::Expr, ex2::Expr)::Expr
    return :($ex1 // $ex2)
end
