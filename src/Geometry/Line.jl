"""
 ```julia
 mutable struct Line{T,aT}
```

***description of mutable struct Line***
            
- `direction :: Point{T}`
***description of direction***
- `offset :: Point{aT}`
***description of offset***
"""
mutable struct Line{T,aT}
    direction :: Point{T}
    offset :: Point{aT}
end
