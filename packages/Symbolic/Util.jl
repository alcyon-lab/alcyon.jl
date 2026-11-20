# Small helpers of alcyon.Symbolic.
#
# Author: Gizem Sungu (gizemsungu), `gizem` branch of alcyon-lab/alcyon.jl, 2021, src/Util.jl.
# Consolidation step 1: the `module Util` wrapper was dropped.

# from gizem (Gizem Sungu), src/Util.jl: push `element` unless it is already there
function putUniqElement(array::Array{Any}, element::Any)
    if length(findall( x -> x == element, array)) == 0
        push!(array, element)
    end
    return array
end

# consolidation step 1: fixed, it pushed the undefined name `element` instead of `e`
function putUniqElement(array::Array{Any}, elements::Array{Any})
    for e in elements
        if length(findall( x -> x == e, array)) == 0
            push!(array, e)
        end
    end
    return array
end
