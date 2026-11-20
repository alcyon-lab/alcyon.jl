# Vertices (`Vertex{T}`): the vertices of polyhedra, with + and - of vectors and vertices.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Author: Zafeirakis
# Zafeirakopoulos (alcyon, 2021: src/Polyhedra/Vertex.jl; PO restructuring 2023:
# packages/Geometry/src/Vertex.jl), with edits by İsmail Tapan (po-expr, 2023). The file was
# packages/Geometry/Vertex.jl until consolidation step 5 (2026), renamed with git mv.

"""
    Vertex(coordinates)

A vertex of a polyhedron: its `coordinates` (a vector of `T`) and their number `dimension`.
`v + w` and `v - w` act on the coordinates (for a vector or another `Vertex`).
"""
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
