abstract type AbstractPolyhedron end
# An abstract polyherdon has the following properties
# vertices :: Union{Array{Vertex},Nothing}
# rays :: Union{Array{Ray},Nothing}
# lines :: Union{Array{Geometry.Line},Nothing}
# inequalities:: Union{Matrix, Nothing}
# equations:: Union{Matrix, Nothing}