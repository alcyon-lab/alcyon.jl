abstract type ConeProperty end
abstract type simplicial <: ConeProperty end
abstract type pointed <: ConeProperty end
abstract type fulldimensional <: ConeProperty end
abstract type forward <: ConeProperty end


struct Cone{numberType} <: AbstractPolyhedron
    apex::Union{Vertex{numberType},Nothing} #Vrep
    rays::Union{Array{Ray{numberType}},Nothing} #Vrep
    openess::Union{Vector{Bool},Nothing} # only valid if simplicial #Vrep

    # Extra
    sign::Bool  # true means positive

    A::Union{Nothing,Array{numberType,2}} # Hrep
    b::Union{Nothing,Array{numberType,1}} # Hrep
    e::Union{Nothing,Array{Bool,1}} # Hrep

    # Properties
    dim::Union{Int32} # dimension
    properties::Union{Nothing,Array{ConeProperty}}

    # Computed quantities
    FP::Union{Nothing,Array{Array{Int64,1},1}}
    det::Union{Nothing,BigInt}
    adim::Union{Nothing,Int64}

    #function Cone(rays::Array{Ray{numberType}}, apex::Vertex{numberType}, openess::Vector{Bool}; dim=Nothing, properties=Nothing, sign=true,  FP=Nothing, det=Nothing) where {numberType}
    #    new{numberType}( apex, [primitive(ray) for ray in rays],openess, dim, properties, sign, FP, det,size(apex)[1])
    #end


    function Cone(rays::Vector{Vector{numberType}}, apex::Vector{numberType}, openess::Vector{Bool}, sign::Bool=true) where {numberType}
        new{numberType}(Vertex(apex), [primitive(Ray{numberType}(ray)) for ray in rays], openess, sign)
    end

    function Cone(rays::Vector{Ray{numberType}}, apex::Vector{numberType}, openess::Vector{Bool}, sign::Bool=true) where {numberType}
        new{numberType}(Vertex(apex), [primitive(ray) for ray in rays], openess, sign)
    end

    function Cone(A::Array{numberType,2}, b::Vector{numberType}; e::Vector{Bool}=Nothing) where {numberType}
        println("in cone hrep")
        if e == Nothing
            e = [true for i in 1::size(b)[1]]
        end
        new{numberType}(Nothing, Nothing, Nothing, A, b, e)
    end
end

function vrep_matrix(cone::Cone{T}) where {T}
    if isempty(cone.rays) || isempty(cone.apex.coordinates)
        throw(ArgumentError("Cone must have rays and apex defined for V-rep."))
    end

    dim = length(cone.rays[1].direction.coordinates)
    vrep = Matrix{T}(undef, dim, length(cone.rays))

    for (i, ray) in enumerate(cone.rays)
        vrep[:, i] = ray.direction.coordinates
    end

    return vrep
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
        if isforward(ray)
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
function flip(cone::Cone)
    sign::Bool = false
    openness = deepcopy(cone.openess)
    rays = deepcopy(cone.rays)
    for i in 1:size(cone.rays, 1)
        if !isforward(cone.rays[i])
            # change direction 
            rays[i] = flip(cone.rays[i])
            # change openess
            openness[i] = !cone.openess[i]
            # change sign   
            sign = !sign
        end
    end
    return Cone(rays, cone.apex.coordinates, openness, xor(sign, cone.sign))
end

function Base.show(io::IO, c::Cone{T}) where {T}
    println(io, "Cone{::$(T)}")
    println(io, "Rays:")
    for ray in c.rays
        println(io, "\t$(ray)")
    end
    println(io, "Apex:")
    println(io, "\t$(c.apex)")
    println(io, "Openness:")
    println(io, "\t$(c.openess)")
    println(io, "Sign:")
    println(io, "\t$(c.sign)")
end
