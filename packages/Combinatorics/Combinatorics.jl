# alcyon.Combinatorics (packages/Combinatorics): lattice points and generating functions of
# polyhedra, LattE file formats, complexes.
#   complexes.jl             abstract complexes (AbstractComplex, PolyhedralComplex)
#   latte.jl                 LattE `.rat` generating functions and H-representation files
#   generating_functions.jl  Brion's theorem, sums of cone generating functions, simplification
#                            and counting by black-box sparse interpolation
#   lattice_points.jl        lattice_points, count_lattice_points of polytopes
#   polyhedral_omega.jl      Polyhedral Omega (POGA, İsmail Tapan; moved here from
#                            alcyon.LinearAlgebra in the concept-placement pass, 2026), and the
#                            method solve(::LinearSystem{ZZ,NN}) of alcyon.LinearAlgebra
#   compat.jl                deprecated alias modules: alcyon.Geometry.GFPolyhedraArithmetic,
#                            alcyon.LinearAlgebra.POGA, alcyon.LinearAlgebra.POGASymbolic
#                            (POGASymbolic, Polyhedral Omega with Symbolics.jl output, is merged
#                            into PolyhedralOmega, `output = :symbolics`)
#   LICENSE.POGA             POGA's and POGASymbolic's MIT license (İsmail Tapan; the two
#                            LICENSE files were identical)
#   benchmarks/, scripts/    standalone (not loaded); archive/: historical code, not loaded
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

Lattice points and generating functions of polyhedra: `generating_function(P)` (Brion's
theorem), `count_lattice_points`, `lattice_points`, `hypercube_brion`, `cone_sum`,
`count_monomials` / `laurent_polynomial` (simplification by black-box sparse interpolation);
the LattE formats (`read_latte_rat`, `write_latte_rat`, `read_latte_hrep`, `latte_polytope`);
the abstract complexes `AbstractComplex`, `PolyhedralComplex`. The generating functions are
`alcyon.Algebra.RationalGeneratingFunction`s. Polyhedral Omega (`PolyhedralOmega`,
`polyhedral_omega`; also the method `solve(::LinearSystem{ZZ,NN})` of `alcyon.LinearAlgebra`):
the generating function of the non-negative integer solutions of `A x ≥ b`.
"""
module Combinatorics

    import Nemo
    import ..Algebra
    import ..Algebra.Polynomials
    import ..Algebra: count_lattice_points, evaluate, nvars
    using ..Algebra: RationalGeneratingFunction, RationalTerm, latte_string, default_variables
    import ..Geometry
    import ..Geometry: generating_function
    using ..Geometry: Polytope, PolyhedralCone, vertices, inequalities, equations,
        ambient_dimension, AbstractPolyhedralComplex

    export generating_function

    include("complexes.jl")
    include("latte.jl")
    include("lattice_points.jl")
    include("generating_functions.jl")
    include("polyhedral_omega.jl")
    include("compat.jl")      # module GFPolyhedraArithmetic (deprecated alias)

    println("Using package Combinatorics.")
end
