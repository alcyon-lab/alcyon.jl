# Complexes: the abstract types `AbstractComplex` (complexes in general: simplicial, cell,
# polyhedral complexes) and `AbstractPolyhedralComplex` (collections of polyhedra closed under
# faces and meeting in common faces; `PolyhedralFan`, fans.jl, is one).
#
# Part of alcyon.Geometry (module file packages/Geometry/Geometry.jl). Authors and origin: the
# alcyon skeleton (src/Combinatorics.jl: `AbstractComplex`; src/Combinatorics/Complex.jl, this
# file, moved with git mv in consolidation step 4: `abstract type PolyhedralComplex end`, which
# was never included); both first appear in Sena Erdoğan's commit c74b82c (2022) of alcyon
# (Zafeirakis Zafeirakopoulos); `AbstractPolyhedralComplex` from alcyon's
# packages/Geometry/AbstractPolyhedralComplex.jl (Zafeirakis Zafeirakopoulos; merged into
# fans.jl in consolidation step 3).
#
# Consolidation step 4: this file was packages/Combinatorics/complexes.jl, and
# alcyon.Combinatorics.PolyhedralComplex became the name of Geometry's
# `AbstractPolyhedralComplex`, which could not be a subtype of `AbstractComplex` because
# Geometry is loaded before Combinatorics. Concept-placement pass (2026): the file moved here
# (git mv) with `AbstractComplex`, and `AbstractPolyhedralComplex` moved in from fans.jl, so that
# `AbstractPolyhedralComplex <: AbstractComplex`. alcyon.Combinatorics re-exports
# `AbstractComplex` and keeps `PolyhedralComplex` (its compat.jl). There is no complex type in
# alcyon.Optimization (packages/Optimization/linear_optimization.jl).

export AbstractComplex, AbstractPolyhedralComplex

"""
    AbstractComplex

Supertype of complexes (simplicial complexes, cell complexes, polyhedral complexes, ...); a
skeleton: its only subtype so far is [`AbstractPolyhedralComplex`](@ref).
`alcyon.Combinatorics.AbstractComplex` is the same type.
"""
abstract type AbstractComplex end

# from packages/Geometry/fans.jl (concept-placement pass, 2026), originally alcyon
# packages/Geometry/AbstractPolyhedralComplex.jl (Zafeirakis Zafeirakopoulos)
"""
    AbstractPolyhedralComplex <: AbstractComplex

Supertype of polyhedral complexes (collections of polyhedra closed under taking faces and
intersecting in common faces); [`PolyhedralFan`](@ref) is its subtype for cones.
`alcyon.Combinatorics.PolyhedralComplex` is the same type.
"""
abstract type AbstractPolyhedralComplex <: AbstractComplex end
