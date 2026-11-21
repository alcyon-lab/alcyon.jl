# alcyon.Visualization (packages/Visualization): all visualization facilities of alcyon.
#   drawing.jl                 the backend-agnostic drawing data (`Drawing`: points, segments,
#                              polygons), `drawing_data`, `visualize`, the backend registry
#   curves.jl                  the topology graph of a plane parametric curve (`draw`), from
#                              the PTOPO port (Christina Katsamaki's PTOPO, Maple; Julia port
#                              2026-11-20); was packages/Geometry/Curves/drawing.jl
#   polyhedra.jl               points, rays, polyhedral cones (clipped to a box), polytopes and
#                              polyhedra (polygons / faces), polyhedral fans
#   minkowski_decomposition.jl Minkowski decompositions (summands and their sum), from the
#                              data-preparation part of MinkowskiDecomposition's
#                              VisualizeDecomposition (İsmail Tapan)
#   svg.jl                     the SVG writer (`svg`, `draw_svg`) for plane drawings
#   scripts/                   minkowski_decomposition_gui.jl (İsmail Tapan's GLMakie GUI)
# Backends: the core is plain Julia (no plotting dependency). Interactive 2D/3D plotting with
# GLMakie is the package extension ext/AlcyonGLMakieExt.jl (`using alcyon, GLMakie`), which
# registers itself here (`register_backend!`); `visualize` then opens a figure instead of
# returning the drawing data.
#
# Created in consolidation step 5 (2026) on the user's request that all visualization
# (curves, polyhedra, ...) live in one module. Authors of the code gathered here: Christina
# Katsamaki (curve drawing, via the PTOPO port), İsmail Tapan (VisualizeDecomposition and the
# GUI of MinkowskiDecomposition, GPL-3.0); the polytope / cone / fan drawing and the SVG writer
# were written for this module. See doc/src/visualization.md (the documentation).

"""
    alcyon.Visualization

Visualization of alcyon's geometric objects. Every drawable object gives plain drawing data
with [`drawing_data`](@ref) (a [`Drawing`](@ref): points, segments and polygons / faces in
`Float64` coordinates), which the backends render: [`svg`](@ref) / [`draw_svg`](@ref) write
plane drawings as SVG without any plotting dependency, and `using GLMakie` next to alcyon
loads the interactive 2D/3D backend (package extension `AlcyonGLMakieExt`), used by
[`visualize`](@ref).

Drawable: parametric plane curves (`Curve`, the topology graph of PTOPO: [`draw`](@ref)),
points and vertices, rays, `PolyhedralCone` (clipped to a box), `Polytope` / `Polyhedron`
(polygons in the plane, faces in space; unbounded ones clipped to a box), `PolyhedralFan`
(its cones clipped to a box) and Minkowski decompositions ([`decomposition_drawing`](@ref):
the polytope, its summands and their sum).
"""
module Visualization

using Printf
import LinearAlgebra
using ..Geometry: Geometry, AbstractPoint, Point, Vertex, Ray, PolyhedralCone, PolyhedralFan, Polyhedron,
    Polytope, HVPolyhedron, maximal_cones, ambient_dimension, vertices, rays, lines, faces, dim,
    isbounded, facets, CalculateSummands, DefaultLib
import ..Geometry.Polyhedra
import ..Geometry: JuliaPolyhedra      # the Polyhedra.jl package (not alcyon.Polyhedra)
using ..Geometry.Curves: Curve, topology, _phi_at, QQ
using ..Arithmetic: RootOf, get_midpoint, compute_rational_in_between

export Drawing, DecompositionDrawing, drawing_data, decomposition_drawing, visualize,
    bounds, draw, draw_svg, svg, register_backend!, backends

include("drawing.jl")
include("curves.jl")
include("polyhedra.jl")
include("minkowski_decomposition.jl")
include("svg.jl")

end # module Visualization
