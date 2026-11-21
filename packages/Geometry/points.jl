# Points: the abstract type `AbstractPoint` and its two coordinate types, `Point{T}` and
# `Vertex{T}` (a vertex of a polyhedron), with + and - of points and vectors.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Author: Zafeirakis
# Zafeirakopoulos (alcyon, 2021: src/Geometry/Point.jl and src/Polyhedra/Vertex.jl; PO
# restructuring 2023: packages/Geometry/src/Point.jl, Vertex.jl), docstrings by Sena Erdoğan
# (2022), edits to Vertex by İsmail Tapan (po-expr, 2023). The file was
# packages/Geometry/Point.jl until consolidation step 5 (2026), renamed with git mv. In the
# concept-placement pass (2026) `AbstractPoint` moved here from the module file Geometry.jl,
# and `Vertex` from vertices.jl (removed): one point concept, both types `<: AbstractPoint`.

# from packages/Geometry/Geometry.jl (concept-placement pass), original author Zafeirakis Zafeirakopoulos
"""
    AbstractPoint

The supertype of alcyon's point types, [`Point`](@ref) and [`Vertex`](@ref): a vector of
`coordinates` and their number `dimension`.
"""
abstract type AbstractPoint end

"""
 ```julia
 struct Point{T}
```

***description of struct Point***
            
- `coordinates :: Array{T}`
***description of set***
- `dimension :: Int64`
***description of operation***

- `function Point(coordinates::Array{T}) where {T}`
***description of function Point***
- `function Point(coordinates::Vector{T}) where {T}`
***description of function Point***
"""
struct Point{T} <: AbstractPoint
    coordinates :: Array{T}
    dimension :: Int64
    
    function Point(coordinates::Array{T}) where {T}
        new{T}(coordinates,size(coordinates)[1])
   end

   function Point(coordinates::Vector{T}) where {T}
        new{T}(Array{T}(coordinates),size(coordinates)[1])
   end

end

# from packages/Geometry/vertices.jl (concept-placement pass, 2026), original author Zafeirakis
# Zafeirakopoulos (edits by İsmail Tapan)
"""
    Vertex(coordinates)

A vertex of a polyhedron: its `coordinates` (a vector of `T`) and their number `dimension`
(an `Int32`). Like [`Point`](@ref) (a point is the same data; the two types differ in the name
and the width of `dimension`), `v + w` and `v - w` act on the coordinates (for a vector or
another `Vertex`).
"""
struct Vertex{T} <: AbstractPoint
     coordinates::Array{T}
     dimension::Int32

     function Vertex(coordinates::Array{T}) where {T}
          new{T}(coordinates, size(coordinates)[1])
     end

     function Vertex(coordinates::Vector{T}) where {T}
          new{T}(Array{T}(coordinates), size(coordinates)[1])
     end
end

# + and - of a point and a vector or a point of the same type (from vertices.jl, where only
# Vertex had them; the concept-placement pass gives them to Point as well)
for P in (:Point, :Vertex), op in (:+, :-)
     @eval begin
          Base.$op(v1::$P{T}, v2::Vector{T}) where {T} = $P(convert(Array{T}, $op(v1.coordinates, v2)))
          Base.$op(v1::$P{T}, v2::$P{T}) where {T} = $P(convert(Array{T}, $op(v1.coordinates, v2.coordinates)))
     end
end

function Base.show(io::IO, v::Vertex{T}) where {T}
     coordinates = join(repr.(v.coordinates), ", ")
     print(io, "Vertex{::$(T)}($(coordinates))")
end
