struct Vertex{T}
     coordinates::Array{T}
     dimension::Int32

     function Vertex(coordinates::Array{T}) where {T}
          new{T}(coordinates, size(coordinates)[1])
     end

     function Vertex(coordinates::Vector{T}) where {T}
          new{T}(Array{T}(coordinates), size(coordinates)[1])
     end
end

function Base.:+(v1::Vertex{T}, v2::Vector{T}) where {T}
     return Vertex(convert(Array{T}, v1.coordinates + v2))
end

function Base.:+(v1::Vertex{T}, v2::Vertex{T}) where {T}
     return Vertex(convert(Array{T}, v1.coordinates + v2.coordinates))
end

function Base.:-(v1::Vertex{T}, v2::Vector{T}) where {T}
     return Vertex(convert(Array{T}, v1.coordinates - v2))
end

function Base.:-(v1::Vertex{T}, v2::Vertex{T}) where {T}
     return Vertex(convert(Array{T}, v1.coordinates - v2.coordinates))
end

function Base.show(io::IO, v::Vertex{T}) where {T}
     coordinates = join(repr.(v.coordinates), ", ")
     print(io, "Vertex{::$(T)}($(coordinates))")
end
