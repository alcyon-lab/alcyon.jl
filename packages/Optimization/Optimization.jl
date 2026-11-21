# alcyon.Optimization (packages/Optimization): optimization in alcyon. A skeleton.
#   linear_optimization.jl   linear optimization (empty)
# Origin: src/Optimization.jl of alcyon (Zafeirakis Zafeirakopoulos; first in Sena Erdoğan's
# commit c74b82c, 2022, see CREDITS.md), which included src/Optimization/LinearOptimization.jl;
# the PO restructuring (2023) moved the latter to packages/Optimization/LinearOptimization.jl.
# Consolidation step 5 (2026): both on the standard layout (git mv): this module file and
# linear_optimization.jl. The module defines no types yet (no abstract types either): the
# complexes it was expected to hold are in alcyon.Geometry (complexes.jl; in
# alcyon.Combinatorics until the concept-placement pass).

"""
    alcyon.Optimization

Optimization: a skeleton (linear optimization, `linear_optimization.jl`, is empty). No type
or function is defined yet.
"""
module Optimization

    include("linear_optimization.jl")

    println("Using package Optimization.")
end
