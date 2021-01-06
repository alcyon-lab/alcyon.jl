module Types


function isIndex(symbol::Symbol)
    symbol_str = string(symbol)
    if match(r"^[a-z]*$", symbol_str) != nothing
        return true
    end
    return false
end


function isOperation(symbol::String)
    if match(r"&<=>+-*", symbol) != nothing
        return true
    end
    return false
end


end
