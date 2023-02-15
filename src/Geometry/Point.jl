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
