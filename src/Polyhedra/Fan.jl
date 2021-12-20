mutable struct PolyhedralFan <: PolyhedralComplex
    # This is a list of sets of cones
    # The i-th element is the set of i-dimensional cones in the fan.
    apex :: Vertex
    cones :: Array{Union{Array{Cone},Nothing}}
end

# Returns the 1-dim cones of the fan as a list of elements of type Ray
def rays(F::PolyhedralFan)
    return [ Ray(r) for r in F.cones[1]]
end

# Returns the apex of the fan
def apex(F::PolyhedralFan)
    return F.apex
end
