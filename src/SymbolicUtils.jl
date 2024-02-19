using Symbolics

function substitude_vector(vector::Vector{T}, subs::Dict) where {T}
    return Vector{T}([isa(x, Num) ? Symbolics.value(Symbolics.substitute(x, subs)) : x for x in vector])
end

function substitude_ray(ray::Ray{T}, subs::Dict) where {T}
    return Ray{T}(
        substitude_vector(ray.direction, subs),
        substitude_vector(ray.apex, subs),
    )
end

function substitude_cone(cone::Cone{T}, subs::Dict) where {T}
    return Cone(
        [substitude_ray(r, subs) for r in cone.rays],
        substitude_vector(cone.apex, subs),
        cone.openness,
        cone.sign,
    )
end
