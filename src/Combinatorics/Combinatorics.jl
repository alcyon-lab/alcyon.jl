# alcyon.Combinatorics (src/Combinatorics): lattice points and generating functions of
# polyhedra, LattE file formats.
#   latte.jl                 LattE `.rat` generating functions (reader, writer `latte_string`)
#                            and H-representation files
#   generating_functions.jl  sums of cone generating functions (cone_sum)
#   (Polyhedral Omega, here from the concept-placement pass to 2026, is in alcyon.LinearAlgebra
#   again, src/LinearAlgebra/polyhedral_omega.jl: it solves a linear Diophantine system)
#   compat.jl                the compatibility names AbstractComplex, PolyhedralComplex (the
#                            complexes are in alcyon.Geometry, complexes.jl, since the
#                            concept-placement pass; this module's complexes.jl moved there);
#                            the deprecated alias module alcyon.Geometry.GFPolyhedraArithmetic
#   benchmarks/, scripts/    standalone (not loaded; the historical code of archive/ was
#                            removed in the clean-up of 2026 and remains in the history)
# Authors: Zafeirakis Zafeirakopoulos and Sena Erdoğan (the module skeleton, src/Combinatorics.jl
# and src/Combinatorics/Complex.jl, which first appear in Sena Erdoğan's commit c74b82c, 2022;
# moved here with git mv in consolidation step 4); Betsani and Zafeirakis Zafeirakopoulos
# (GFPolyhedraArithmetic); İsmail Tapan (his Polyhedral Omega implementation,
# github.com/ismltpn/POGA, and its Symbolics.jl version: the generating functions of cones, in
# alcyon.Geometry; Polyhedral Omega, in alcyon.LinearAlgebra). See
# docs/src/Combinatorics/index.md (the documentation).
#
# This module has the same name as the Combinatorics.jl package, which alcyon does not use (the
# alternative Minkowski decomposition of XLVII-47 used it until its port in the clean-up of 2026,
# now type_cones.jl and chamber_complex.jl in alcyon.Geometry); an absolute `import Combinatorics`
# would get the package.

"""
    alcyon.Combinatorics

Lattice points and generating functions of polyhedra: `cone_sum`;
the LattE formats (`read_latte_rat`, `write_latte_rat`, `latte_string`, `read_latte_hrep`,
`latte_polytope`); re-exported for compatibility (concept-placement pass): Brion's
`generating_function(P)`, `tangent_cones`, `count_lattice_points`, `lattice_points`,
`hypercube_brion` (of `alcyon.Geometry`) and `count_monomials` / `laurent_polynomial`
(simplification by black-box sparse interpolation, of `alcyon.Algebra`);
the abstract complexes `AbstractComplex`, `PolyhedralComplex` (compatibility names of
`alcyon.Geometry`'s complexes). The generating functions are
`alcyon.Algebra.RationalGeneratingFunction`s. Polyhedral Omega, which computes the
generating function of the non-negative integer solutions of `A x ≥ b`, is
`alcyon.LinearAlgebra.solve` on a `LinearSystem{ZZ,NN}` (it solves a linear Diophantine
system; in this module from the concept-placement pass to 2026).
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
    include("compat.jl")      # AbstractComplex, PolyhedralComplex; module GFPolyhedraArithmetic (deprecated alias)

    println("Using package Combinatorics.")
end
