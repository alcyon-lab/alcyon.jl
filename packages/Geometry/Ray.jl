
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
    direction::Point{T}
    apex::Vertex{T} # If Nothing then assumed to be the origin

    function Ray{T}(direction::Point{T}) where {T}
        new{T}(direction, Vertex(Vector{T}([0 for i in 1:size(direction.coordinates)[1]])))
    end

    function Ray{T}(direction::Array{T}) where {T}
        Ray{T}(Point(direction, size(direction)[1]))
    end

    function Ray{T}(direction::Vector{T}) where {T}
        Ray{T}(Point(direction), Vertex(convert(Vector{T}, [0 for i in 1:size(direction)[1]])))
    end

    function Ray{T}(direction::Vector{T}, apex::Vertex{T}) where {T}
        new{T}(Point(direction), apex)
    end

    function Ray{T}(direction::Point{T}, apex::Vertex{T}) where {T}
        new{T}(direction, apex)
    end
end

function Base.:+(ray1::Ray{T}, ray2::Ray{T}) where {T}
    return Ray{T}(convert(Vector{T}, ray1.direction.coordinates + ray2.direction.coordinates), ray1.apex + ray2.apex)
end

function Base.:-(ray1::Ray{T}, ray2::Ray{T}) where {T}
    return Ray{T}(convert(Vector{T}, ray1.direction.coordinates - ray2.direction.coordinates), ray1.apex - ray2.apex)
end

function Base.:*(ray::Ray{T}, scalar::T) where {T}
    return Ray{T}(convert(Vector{T}, ray.direction.coordinates * scalar), ray.apex)
end

function Base.:-(ray::Ray{T}) where {T}
    return ray * -1
end

function Base.:*(scalar::T, ray::Ray{T}) where {T}
    return ray * scalar
end

function Base.show(io::IO, r::Ray{T}) where {T}
    direction = join(repr.(r.direction.coordinates), ", ")
    apex = join(repr.(r.apex.coordinates), ", ")
    print(io, "Ray{::$(T)} ($(direction)) apex: ($(apex))")
end


# Check if the first non-zero element of the ray is positive
function isforward(ray::Ray)
    for e in ray.direction.coordinates
        if e == 0
            continue
        elseif e > 0
            return true
        else
            return false
        end
    end
end

# Change the direction of the ray
function flip!(ray::Ray{T}) where {T}
    ray.direction = Point(Vector{T}([-e for e in ray.direction.coordinates]))
end

function flip(ray::Ray{T}) where {T}
    return Ray{T}(Point(Vector{T}([-e for e in ray.direction.coordinates])))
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
    filtered_coordinates = collect(map(x -> Integer(x), filter(x -> isinteger(x), ray.direction.coordinates)))
    if isempty(filtered_coordinates)
        return ray
    end
    g = gcd(filtered_coordinates)
    if g == 0
        g = 1
    end
    # Throw exception if convert(T,e/g) should not happen
    return Ray{T}(convert(Vector{T}, [e // g for e in ray.direction.coordinates]), ray.apex)
end

