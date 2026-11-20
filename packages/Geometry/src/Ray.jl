
"""
 ```julia
 struct Ray{T}
```

*** A ray has an apex, which a Vertex, and a direction, which is a Point. ***
            
- `apex :: Vertex{T}`
*** The apex is a Vertex parametrized by type T ***
- `direction :: Point{T}`
*** The direction is a Point parametrized by type T ***

- `function Ray(direction::Point{T}, apex::Vertex{T}) where {T}`
***description of function Ray***

- `function Ray(direction::Point{T}) where {T}`
***description of function Ray***
"""

struct Ray{T}
    direction :: Point{T}
    apex :: Vertex{T} # If Nothing then assumed to be the origin

    function Ray(direction::Point{T}) where {T}
        new{T}(direction,Vertex([ 0 for i in 1:size(direction.coordinates)[1]]))
    end

    function Ray(direction::Array{T}) where {T}
        Ray(Point(direction,size(direction)[1]))
    end

    function Ray(direction::Vector{T}) where {T}
        Ray(Point(direction),Vertex([ 0 for i in 1:size(direction)[1]]))
    end

    function Ray(direction::Vector{T}, apex::Vertex{T}) where {T}
        new{T}(Point(direction), apex)
    end

    function Ray(direction::Point{T}, apex::Vertex{T}) where {T}
        new{T}(direction, apex)
    end

end

# Check if the first non-zero element of the ray is positive
function isforward(ray::Ray)
    for e in ray.direction 
        if e==0
            pass 
        elseif e>0
            return true 
        else 
            return false
        end
    end
end

# Change the direction of the ray
function flip!(ray::Ray)
    ray.direction  = [-e for e in ray.direction]
end

# Make the ray primitive, i.e., gcd of entries is 1.
#=
function primitive!(ray::Ray{T}) where {T}
    g = gcd(ray.direction.coordinates)
    # TODO check the type of e/g. We know it is divisible.
    return ray.direction.coordinates = Vertex([convert(T,e/g) for e in ray.direction.coordinates])
end
=#

# Make the ray primitive, i.e., gcd of entries is 1.
function primitive(ray::Ray{T}) where {T}
    g = gcd(ray.direction.coordinates)
    # Throw exception if convert(T,e/g) should not happen
    return Ray([convert(T,e/g) for e in ray.direction.coordinates],ray.apex)
end

