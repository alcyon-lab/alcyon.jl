mutable struct Vertex{T}
    coordinates :: Array{T}
    dimension :: Int32
    label :: Union{Nothing, String}

    function Vertex(coordinates::Array{T}) where {T}
         new{T}(coordinates,size(coordinates)[1],Nothing)
    end

    function Vertex(coordinates::Array{T}, label::String) where {T}
         new{T}(coordinates,size(coordinates)[1],label)
    end
end
