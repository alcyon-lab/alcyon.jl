# alcyon.Polyhedra: deprecated alias module for the polyhedra of alcyon.Geometry.
#
# Origin: src/Polyhedra.jl of alcyon (Zafeirakis Zafeirakopoulos, 2021; PO restructuring 2023),
# moved here with git mv in consolidation step 3. The module defined AbstractPolytope,
# included Polyhedron.jl, Polytope.jl, Fan.jl and AbstractPolyhedralComplex.jl, and (since
# consolidation step 1) re-exported Vertex, Ray and the cones of alcyon.Geometry. In
# consolidation step 3 all these types moved into alcyon.Geometry (polyhedra.jl, polytopes.jl,
# fans.jl), so this module only re-exports them. Included by src/alcyon.jl after
# alcyon.Geometry (it is alcyon.Polyhedra, not a submodule of Geometry, whose name `Polyhedra`
# is the Polyhedra.jl package).

"""
    alcyon.Polyhedra

Deprecated: use alcyon.Geometry. Re-exports `Vertex`, `Ray`, `PolyhedralCone`, `Polyhedron`,
`Polytope`, `PolyhedralFan`, with the old names `Cone` (= `PolyhedralCone`) and `Fan`
(= `PolyhedralFan`).
"""
module Polyhedra
    using ..Geometry: AbstractPolyhedron, AbstractPolytope, AbstractPolyhedralComplex,
        AbstractCone, Vertex, Ray, PolyhedralCone, Polyhedron, Polytope, PolyhedralFan,
        normal_fan, ConeProperty, simplicial, pointed, fulldimensional, forward,
        flip, flip!, isforward, primitive, vrep_matrix

    export Vertex, Polyhedron, Polytope, Cone, PolyhedralCone, Fan, PolyhedralFan, Ray

    # deprecated name of Geometry.PolyhedralCone (alcyon's Cone, packages/Geometry/src/Cone.jl,
    # was merged into it in consolidation step 1)
    "Deprecated name of `alcyon.Geometry.PolyhedralCone` (alcyon's original `Cone`, merged into it in consolidation step 1)."
    const Cone = PolyhedralCone
    # consolidation step 3: fixed. The module exported `Fan`, but the type in Fan.jl was named
    # PolyhedralFan, so `Fan` was undefined; it is now the deprecated name of PolyhedralFan.
    "Deprecated name of `alcyon.Geometry.PolyhedralFan` (the name `Fan` was exported but undefined until consolidation step 3)."
    const Fan = PolyhedralFan

    println("Using package Polyhedra.")
end
