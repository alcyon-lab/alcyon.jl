# The abstract polyhedron type `AbstractPolyhedron`, the root of the polyhedra hierarchy
# (AbstractCone, AbstractPolytope, Polyhedron, Polytope).
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Author: Zafeirakis
# Zafeirakopoulos (alcyon, 2021: src/Polyhedra/AbstractPolyhedron.jl; PO restructuring 2023:
# packages/Geometry/src/AbstractPolyhedron.jl). The file was
# packages/Geometry/AbstractPolyhedron.jl until consolidation step 5 (2026), renamed with git mv.

"""
    AbstractPolyhedron

The root of the polyhedra hierarchy of alcyon: [`AbstractCone`](@ref) (`PolyhedralCone`),
`AbstractPolytope`, [`Polyhedron`](@ref), [`Polytope`](@ref).
"""
abstract type AbstractPolyhedron end
# An abstract polyherdon has the following properties
# vertices :: Union{Array{Vertex},Nothing}
# rays :: Union{Array{Ray},Nothing}
# lines :: Union{Array{Geometry.Line},Nothing}
# inequalities:: Union{Matrix, Nothing}
# equations:: Union{Matrix, Nothing}