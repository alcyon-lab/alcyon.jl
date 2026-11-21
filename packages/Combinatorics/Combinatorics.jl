# alcyon.Combinatorics (packages/Combinatorics): lattice points and generating functions of
# polyhedra, LattE file formats, Polyhedral Omega.
#   latte.jl                 LattE `.rat` generating functions (reader, writer `latte_string`)
#                            and H-representation files
#   generating_functions.jl  sums of cone generating functions (cone_sum)
#   polyhedral_omega.jl      Polyhedral Omega (POGA, İsmail Tapan; moved here from
#                            alcyon.LinearAlgebra in the concept-placement pass, 2026), and the
#                            method solve(::LinearSystem{ZZ,NN}) of alcyon.LinearAlgebra
#   compat.jl                the compatibility names AbstractComplex, PolyhedralComplex (the
#                            complexes are in alcyon.Geometry, complexes.jl, since the
#                            concept-placement pass; this module's complexes.jl moved there);
#                            deprecated alias modules: alcyon.Geometry.GFPolyhedraArithmetic,
#                            alcyon.LinearAlgebra.POGA, alcyon.LinearAlgebra.POGASymbolic
#                            (POGASymbolic, Polyhedral Omega with Symbolics.jl output, is merged
#                            into PolyhedralOmega, `output = :symbolics`)
#   LICENSE.POGA             POGA's and POGASymbolic's MIT license (İsmail Tapan; the two
#                            LICENSE files were identical)
#   benchmarks/, scripts/    standalone (not loaded; the historical code of archive/ was
#                            removed in the clean-up of 2026 and remains in the history)
# Authors: Zafeirakis Zafeirakopoulos and Sena Erdoğan (the module skeleton, src/Combinatorics.jl
# and src/Combinatorics/Complex.jl, which first appear in Sena Erdoğan's commit c74b82c, 2022;
# moved here with git mv in consolidation step 4); Betsani and Zafeirakis Zafeirakopoulos
# (GFPolyhedraArithmetic); İsmail Tapan (POGA: the generating functions of cones, in
# alcyon.Geometry; POGA and POGASymbolic, Polyhedral Omega, polyhedral_omega.jl). See
# doc/src/combinatorics.md (the documentation).
#
# This module has the same name as the Combinatorics.jl package, which alcyon does not use (only
# the alternative Minkowski decomposition in packages/Geometry/alternatives/ does, in its own
# environment packages/Geometry/alternatives/test); an absolute `import Combinatorics` would get the package.

"""
    alcyon.Combinatorics

Lattice points and generating functions of polyhedra: Polyhedral Omega (below), `cone_sum`;
the LattE formats (`read_latte_rat`, `write_latte_rat`, `latte_string`, `read_latte_hrep`,
`latte_polytope`); re-exported for compatibility (concept-placement pass): Brion's
`generating_function(P)`, `tangent_cones`, `count_lattice_points`, `lattice_points`,
`hypercube_brion` (of `alcyon.Geometry`) and `count_monomials` / `laurent_polynomial`
(simplification by black-box sparse interpolation, of `alcyon.Algebra`);
the abstract complexes `AbstractComplex`, `PolyhedralComplex` (compatibility names of
`alcyon.Geometry`'s complexes). The generating functions are
`alcyon.Algebra.RationalGeneratingFunction`s. Polyhedral Omega (`PolyhedralOmega`,
`polyhedral_omega`; also the method `solve(::LinearSystem{ZZ,NN})` of `alcyon.LinearAlgebra`):
the generating function of the non-negative integer solutions of `A x ≥ b`.
"""
module Combinatorics

    import Nemo
    import ..Algebra
    import ..Algebra.Polynomials
    import ..Algebra: evaluate, nvars, load_rat_blackbox
    using ..Algebra: RationalGeneratingFunction, RationalTerm, default_variables
    import ..Geometry
    import ..Geometry: generating_function
    using ..Geometry: Polytope, PolyhedralCone, vertices, inequalities, equations,
        ambient_dimension

    # concept-placement pass (2026): Brion's theorem and the lattice points of polytopes are in
    # alcyon.Geometry (polytopes.jl, lattice_points.jl), the simplification by sparse
    # interpolation in alcyon.Algebra (rational_function_simplification.jl); re-exported here,
    # where they were (the same bindings, so `using alcyon` has no ambiguity)
    using ..Geometry: tangent_cones, lattice_points, count_lattice_points,
        hypercube_generating_function, hypercube_brion
    using ..Algebra: count_monomials, laurent_polynomial, native_simplify_count
    export generating_function, tangent_cones, lattice_points, count_lattice_points,
        hypercube_generating_function, hypercube_brion, count_monomials, laurent_polynomial,
        native_simplify_count, load_rat_blackbox

    include("latte.jl")
    include("generating_functions.jl")
    include("polyhedral_omega.jl")
    include("compat.jl")      # AbstractComplex, PolyhedralComplex; module GFPolyhedraArithmetic (deprecated alias)

    println("Using package Combinatorics.")
end
