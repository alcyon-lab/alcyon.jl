
mutable struct Polyhedron <: AbstractPolyhedron
    vertices :: Union{Array{Vertex},Nothing}
    rays :: Union{Array{Ray},Nothing}
    lines :: Union{Array{Geometry.Line},Nothing}
    inequalities:: Union{Matrix, Nothing}
    equations:: Union{Matrix, Nothing}
end

