module Util


function putUniqElement(array::Array{Any}, element::Any)
    if length(findall( x -> x == element, array)) == 0
        push!(array, element)
    end
    return array
end

function putUniqElement(array::Array{Any}, elements::Array{Any})
    for e in elements
        if length(findall( x -> x == e, array)) == 0
            push!(array, element)
        end
    end
    return array
end

end
