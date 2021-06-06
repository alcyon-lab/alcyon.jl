mutable struct Cone{T, aT} <: AbstractPolyhedron
    apex :: Union{Vertex{aT},Nothing}
    rays :: Union{Array{Ray{T}},Nothing}
    openess :: Vector{Bool} # only valid if simplicial

    # Properties
    dim :: Union{Nothing,Int32} # dimension
    adim :: Int32 # ambient dimension
    nrays :: Int32 # number of generators
    pointed :: Union{Nothing,Bool}
    simplicial :: Union{Nothing,Bool}

    # Computed quantities
    FP :: Union{Nothing,Array{Array{Int64,1},1}}
    det :: Union{Nothing,BigInt}

    # Extra
    coefficient :: Union{Nothing, Int32}
    label :: Union{Nothing, String}

    function Cone(rays::Array{Ray{T}}, apex::Vertex{aT}, openess::Vector{Bool}, adim::Int32, nrays::Int32;
        dim=Nothing, pointed=Nothing, simplicial=Nothing, FP=Nothing, det=Nothing, coefficient=Nothing, label=Nothing) where {T, aT}
        new{T,aT}(rays, apex, openess, adim, nrays, dim, pointed, simplicial, FP, det, coefficient, label)
    end


end
