abstract type ConeProperty end 
abstract type simplicial <: ConeProperty end 
abstract type pointed <: ConeProperty end 
abstract type fulldimensional <: ConeProperty end 
abstract type forward <: ConeProperty end 


struct Cone{numberType} <: AbstractPolyhedron
    apex :: Union{Vertex{numberType},Nothing} #Vrep
    rays :: Union{Array{Ray{numberType}},Nothing} #Vrep
    openess :: Union{Vector{Bool},Nothing} # only valid if simplicial #Vrep
    A :: Union{Nothing, Array{numberType,2}} # Hrep
    b :: Union{Nothing, Array{numberType,1}} # Hrep
    e :: Union{Nothing, Array{Bool,1}} # Hrep

    # Properties
    dim :: Union{Int32} # dimension
    properties::Union{Nothing,Array{ConeProperty}}

     # Extra
    sign::  Union{Nothing, Bool}  # true means positive
    
    # Computed quantities
    FP :: Union{Nothing,Array{Array{Int64,1},1}}
    det :: Union{Nothing,BigInt}
    adim:: Union{Nothing,Int64}

    #function Cone(rays::Array{Ray{numberType}}, apex::Vertex{numberType}, openess::Vector{Bool}; dim=Nothing, properties=Nothing, sign=true,  FP=Nothing, det=Nothing) where {numberType}
    #    new{numberType}( apex, [primitive(ray) for ray in rays],openess, dim, properties, sign, FP, det,size(apex)[1])
    #end


    function Cone(rays::Vector{Vector{numberType}}, apex::Vector{numberType}, openess::Vector{Bool}) where {numberType}
        new{numberType}(Vertex(apex), [primitive(Ray(ray)) for ray in rays], openess)
    end

  
    function Cone(A::Array{numberType,2}, b::Vector{numberType}; e::Vector{Bool}=Nothing) where {numberType}
        println("in cone hrep")
        if e==Nothing
            e =  [ true for i in 1::size(b)[1]]
        end 
        new{numberType}(Nothing, Nothing, Nothing, A, b, e)
    end    
end

"""
 ```julia
 function isforward(cone::Cone)
```

***description of function isforward***
"""
function isforward(cone::Cone)
    # If the forward property is already compouted return immediately
    # TODO: check that the rays do not change, otherwise recompute forward
    if forward in cone.properties
        return true
    end

    for ray in cone.rays
        if !forward(ray) 
            return false
        end
    end
    push!(cone.properties, forward)
    return true
end
 

"""
 ```julia
 function flip!(cone::Cone)
```

***description of function flip!***
"""
function flip!(cone::Cone)
    sign::Bool = true
    for i in 1:size(cone.rays)[1]
        if !forward(cone.rays[i]) 
            # change direction 
            flip(cone.rays[i])
            # change openess
            cone.openess[i]=!cone.openess[i]
            # change sign   
            sign = !sign  
        end     
    end
    cone.sign = cone.sign || sign
end