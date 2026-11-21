# Lines (`Line{T,aT}`): a direction and an offset point.
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Author: Zafeirakis
# Zafeirakopoulos (alcyon, 2021: src/Geometry/Line.jl; PO restructuring 2023:
# packages/Geometry/src/Line.jl), docstrings by Sena Erdoğan (2022). The file was
# packages/Geometry/Line.jl until consolidation step 5 (2026), renamed with git mv. `AbstractLine`
# moved here from the module file Geometry.jl in the concept-placement pass (2026).

# from packages/Geometry/Geometry.jl (concept-placement pass, 2026), original author Zafeirakis Zafeirakopoulos
"""
    AbstractLine

The supertype of alcyon's line types ([`Line`](@ref)).
"""
abstract type AbstractLine end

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
mutable struct Line{T,aT} <: AbstractLine
    direction :: Point{T}
    offset :: Point{aT}
end
