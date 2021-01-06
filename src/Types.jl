module Types


function isIndex(symbol::Symbol)
    symbol_str = string(symbol)
    if match(r"^[a-z]*$", symbol_str) != nothing
        return true
    end
    return false
end


function isOperation(symbol::Symbol)
    operations = ["+", "-", ">=", "<=", "==", "*", "&", "%"]
    if string(symbol) in operations
        return true
    end
    return false
end




#=======================================================================#

function getIndices(expr::Expr)
    indices = Array{Symbol,1}(undef,0)
    for arg in expr.args
        println(arg)
        if arg isa Symbol
            if isIndex(arg)
                println(arg)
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

function getOperations(symbols::Array{Symbol})
    operations = Array{Symbol,1}(undef,0)
    for symbol in symbols
        if isOperation(arg)
            push!(operations, arg)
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

function getExpressions(expr::Expr)
    expressions = Array{Expr,1}(undef,0)
    for arg in expr.args
        println(arg)
        if arg isa Expr
            expressions = getExpressions(arg, expressions)
        end
    end
    #push!(expressions, expr)
    return expressions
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

end
