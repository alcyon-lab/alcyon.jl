mutable struct Ray{T,aT}
    direction :: Vertex{T}
    apex :: Union{Vertex{aT},Nothing} # If Nothing then assumed to be the origin

    function Ray(direction::Vertex{T}) where {T}
        new{T,aT}(direction, Nothing)
    end

    function Ray(direction::Array{T}) where {T}
        Ray(Vertex(direction))
    end

    function Ray(direction::Vertex{T}, apex::Vertex{aT}) where {T,aT}
        new{T,aT}(direction, apex)
    end

    function Ray(direction::Array{T}, apex::Array{aT}) where {T,aT}
        Ray(Vertex(direction), Vertex(apex))
    end

end
