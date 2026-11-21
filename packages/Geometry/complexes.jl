# Abstract complexes.
#
# Part of alcyon.Combinatorics. Authors and origin: the alcyon skeleton (src/Combinatorics.jl:
# `AbstractComplex`; src/Combinatorics/Complex.jl, this file, moved with git mv in consolidation
# step 4: `abstract type PolyhedralComplex end`, which was never included); both first appear
# in Sena Erdoğan's commit c74b82c (2022) of alcyon (Zafeirakis Zafeirakopoulos).
#
# Consolidation step 4: alcyon.Geometry already had an abstract polyhedral complex,
# `AbstractPolyhedralComplex` (packages/Geometry/fans.jl; `PolyhedralFan <: AbstractPolyhedralComplex`),
# so `PolyhedralComplex` is now that type. It cannot also be made a subtype of
# `AbstractComplex`: alcyon.Geometry is loaded before alcyon.Combinatorics (moving
# `AbstractComplex` below Geometry is left for later). There is no complex type in
# alcyon.Optimization (packages/Optimization/LinearOptimization.jl).

export AbstractComplex, PolyhedralComplex

"""    AbstractComplex  -- supertype of complexes (simplicial, cell complexes, ...); a skeleton"""
abstract type AbstractComplex end

"""    PolyhedralComplex  -- alcyon.Geometry.AbstractPolyhedralComplex (consolidation step 4)"""
const PolyhedralComplex = AbstractPolyhedralComplex
