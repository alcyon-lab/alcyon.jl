# Points (`Point{T}`): the coordinates and dimension of a point.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Author: Zafeirakis
# Zafeirakopoulos (alcyon, 2021: src/Geometry/Point.jl; PO restructuring 2023:
# packages/Geometry/src/Point.jl), docstrings by Sena Erdoğan (2022). The file was
# packages/Geometry/Point.jl until consolidation step 5 (2026), renamed with git mv.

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
struct Point{T}
    coordinates :: Array{T}
    dimension :: Int64
    
    function Point(coordinates::Array{T}) where {T}
        new{T}(coordinates,size(coordinates)[1])
   end

   function Point(coordinates::Vector{T}) where {T}
        new{T}(Array{T}(coordinates),size(coordinates)[1])
   end

end
