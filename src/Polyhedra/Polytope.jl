
mutable struct Polytope <: AbstractPolytope
    vertices :: Union{Array{Vertex},Nothing}
    inequalities:: Union{Matrix, Nothing}
    equations:: Union{Matrix, Nothing}
end

function normal_fan(P::Polytope)::PolyhedralFan

end
