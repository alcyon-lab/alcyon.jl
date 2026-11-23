# alcyon.Geometry, module file (src/Geometry/Geometry.jl). Authors: Zafeirakis Zafeirakopoulos
# (consolidation, 2026) and Sena Erdoğan (the alcyon skeleton); the topic files name the authors
# of their code.
"""
    alcyon.Geometry

Geometry: points, lines, vertices; polyhedral cones (`PolyhedralCone`, `Ray`,
`CombinationOfCones`, MacMahon lifting, elimination, fundamental parallelepipeds, generating
functions; see cones.jl); polyhedra and polytopes (`Polyhedron`, `Polytope`: H/V-representations
with a Polyhedra.jl backend, faces, tangent cones, containment, intersection, Minkowski sum);
the lattice points of polytopes and their generating function (Brion's theorem:
`generating_function(P)`, `count_lattice_points`, `lattice_points`); complexes
(`AbstractComplex`, `AbstractPolyhedralComplex`), polyhedral fans and normal fans; chamber
complexes of matrices (`chamber_complex`); type cones and the Minkowski decomposition of
polytopes (`minkowski_decomposition`, `indecomposable_summands`). Nested modules: `Curves`
(parametric curves and their topology (PTOPO), implicit curves; `Curve`, `parametrization`,
... are re-exported here), and the deprecated aliases `MinkowskiDecomposition`, `PTOPO` and
`GFPolyhedraArithmetic` (bound by src/alcyon.jl; the code is in alcyon.Combinatorics and
alcyon.Algebra.Polynomials). Drawing these objects is the job of `alcyon.Visualization`
(consolidation step 5), loaded after this module.
"""
module Geometry

    export Point, Line, Vertex, AbstractPolyhedron

    # used by cones.jl (consolidation step 1)
    using LinearAlgebra: diagm
    import LinearAlgebra
    import IterTools
    import CDDLib
    import Polyhedra                         # the Polyhedra.jl package (not alcyon.Polyhedra)
    const JuliaPolyhedra = Polyhedra         # the name used in cones.jl
    # the vendored SmithNormalForm.jl, nested in alcyon.LinearAlgebra (loaded before Geometry
    # since the concept-placement pass; `import ..LinearAlgebra: …` does not rebind the stdlib
    # LinearAlgebra imported above)
    import ..LinearAlgebra: SmithNormalForm
    # exact linear algebra (conversion to Rational{BigInt}, rank over QQ): alcyon.LinearAlgebra's
    # exact_linear_algebra.jl, from cones.jl since the concept-placement pass
    import ..LinearAlgebra: _exact, _exact_matrix, _rank
    # the primitive integer vector on a rational ray (alcyon.Arithmetic, numbers.jl; was
    # cones.jl's _primitive_integer until the concept-placement pass)
    using ..Arithmetic: primitive_integer_vector
    # Symbolics.jl (a dependency of alcyon): cone entries may be Symbolics `Num`s
    # (`substitute_entry`, cones.jl); imported, not `using`, so that its names do not clash
    import Symbolics
    # the symbolic values of alcyon.Arithmetic (alcyon.Symbolic's Value until 2026): symbolic apex
    # entries, their substitution, the affine forms of the parametric elimination
    import ..Arithmetic
    using ..Arithmetic: Symbolic, issymbolic, substitute, affine_simplify, affine_form
    # consolidation step 3: `backend` of alcyon.Algebra, extended to polyhedra
    import ..Algebra: backend
    # consolidation step 4: the generating functions of cones are RationalGeneratingFunctions
    using ..Algebra: RationalGeneratingFunction, RationalTerm, to_fraction, to_expression,
        expression_string, default_variables
    # concept-placement pass: Brion's theorem and the lattice points of polytopes are here
    # (lattice_points.jl); their counting by sparse interpolation is alcyon.Algebra's
    using ..Algebra: nvars, count_monomials, evaluate   # evaluate: the RationalGeneratingFunction method
    # deprecated: Geometry.mgcd, reachable since consolidation step 3 (the curve code was here,
    # tested in packages/Geometry/test/ptopo.jl, now test/Geometry/Curves/runtests.jl) through the polynomial imports removed in the
    # concept-placement pass; the multivariate gcd is alcyon.Algebra.Polynomials.mgcd
    using ..Algebra.Polynomials: mgcd
    # used by chamber_complex.jl, type_cones.jl, minkowski_decomposition.jl, cones.jl and
    # polyhedra_backend.jl (the code of MinkowskiDecomposition and XLVII-47, written with
    # `using Polyhedra`; `rays`, `lines`, `dim` are
    # alcyon's own here and are called qualified, Polyhedra.rays, there)
    using LinearAlgebra: dot, norm
    using LinearAlgebraX: nullspacex
    using Polyhedra: HalfSpace, HyperPlane, conichull, hrep, removehredundancy!,
        removevredundancy!, halfspaces, allhalfspaces, points

    # consolidation step 5: the files Point.jl, Line.jl, AbstractPolyhedron.jl, Vertex.jl were
    # renamed to the lowercase topic files below (git mv)
    include("points.jl")
    include("lines.jl")

    # consolidation step 1: AbstractPolyhedron and Vertex are loaded here (before, by
    # alcyon.Polyhedra), because the cones need them; alcyon.Polyhedra re-exports them. Since
    # the concept-placement pass Vertex is in points.jl (vertices.jl removed), and AbstractPoint,
    # AbstractLine are in points.jl, lines.jl.
    include("abstract_polyhedra.jl")
    include("fourier_motzkin.jl")    # Fourier–Motzkin elimination (2026)
    include("cones.jl")              # PolyhedralCone, Ray, CombinationOfCones, ...

    # consolidation step 3
    include("polyhedra_backend.jl")  # Polyhedra.jl backend: DefaultLib, conversions
    include("polyhedra.jl")          # Polyhedron, Polytope (H/V), containment, ∩, Minkowski sum
    include("polytopes.jl")          # faces, f-vector, tangent cones
    include("lattice_points.jl")     # Brion's generating function, lattice points (concept-placement pass)
    include("complexes.jl")          # AbstractComplex, AbstractPolyhedralComplex (concept-placement pass)
    include("fans.jl")               # PolyhedralFan, normal_fan
    # the chamber complex of a matrix is its own topic: it defines U(A) and the chamber of b,
    # and the type cones and the Minkowski decomposition are built on it, not the other way
    # round (layout restructure of 2026: until then the walk computed each chamber with
    # BuildCleanUAb of type_cones.jl). XLVII-47's alternative methods are in these files, next
    # to the default ones (after the port off Oscar, clean-up of 2026, they were in
    # minkowski_alternatives.jl for a while).
    include("chamber_complex.jl")    # U(A), the chamber of b, ChamberComplex, chamber_complex (method = :walk / :subsets)
    include("type_cones.jl")         # the type cone U(A)_b (BuildUAb, BuildCleanUAb; method = :type_cone / :normal_fan / :chamber)
    include("minkowski_decomposition.jl")   # CalculateSummands, minkowski_decomposition, ...

    # consolidation step 4: alcyon.Geometry.Curves (src/Geometry/Curves): parametric
    # curves and their topology (PTOPO), implicit curves. The step-3 names of alcyon.Geometry
    # (curves.jl) are re-exported, `example` stays reachable as Geometry.example.
    include("Curves/Curves.jl")
    using .Curves
    using .Curves: example
    export Curves, Curve, ParametricCurve, parametrization, is_proper, make_proper,
        is_there_point_at_infinity, get_phi, get_assoc, ImplicitCurve

    """
        alcyon.Geometry.MinkowskiDecomposition

    Deprecated alias module (consolidation step 3): the code of the MinkowskiDecomposition
    subpackage (İsmail Tapan) is now part of alcyon.Geometry (minkowski_decomposition.jl,
    chamber_complex.jl, polyhedra_backend.jl). This module re-exports its old API.
    """
    module MinkowskiDecomposition
        using ..Geometry: CalculateSummands, ChamberComplex, VisualizeDecomposition, DefaultLib,
            BuildPolyhedraPolytope, BuildHyperPlanesAndHalfSpaces, GetRaysOfKernel,
            BuildOrthantCone, BuildUACone, GetAllFacesOfPolytope, GetEnclosingHyperPlaneIndices,
            CalculateLambdas, BuildSummandsFromUAb, BuildUAb, CalculateSumOfSummands,
            SelectPointInsideCone, GetFacetsOfCone, GetFacetNormalsOfCone, CompareCones,
            IsInsideAnotherCone, IsInsideAnotherCone2, RaysOfFacets, FindOuterFeasibleBs,
            BuildCleanUAb
        export CalculateSummands, ChamberComplex, VisualizeDecomposition
    end

    # alcyon.Geometry.GFPolyhedraArithmetic: since consolidation step 4 a deprecated alias module
    # defined in src/Combinatorics/compat.jl and bound here by src/alcyon.jl

    """
        alcyon.Geometry.PTOPO

    Deprecated alias module (consolidation step 4): the PTOPO port (parametric curve topology;
    Christina Katsamaki's Maple package, Julia port 2026) is now alcyon.Geometry.Curves
    (src/Geometry/Curves/parametric_curves.jl); its drawing (`draw`, `draw_svg`) is in
    alcyon.Visualization since consolidation step 5 (src/Visualization/curves.jl; the two
    names are bound here by src/alcyon.jl, after Visualization is loaded). This module
    re-exports its old API.
    """
    module PTOPO
        using ..Curves: Curve, parametrization, is_proper, make_proper,
            is_there_point_at_infinity, compute_points, get_phi, get_assoc, get_box, topology,
            isolated_points, point_at_infinity, poles, extreme_points, cusps,
            double_points, boundary_points, point_summary, example, mgcd, Box2D,
            compute_poles, compute_point_at_infinity, compute_double_points_and_cusps,
            compute_extreme_points, compute_bounding_box, compute_intersections_with_box_2,
            compute_isolated_points, random_reparametrization, initialize!
        # PTOPO's name of the coefficient type (in Curves until the concept-placement pass; not
        # exported, like SLV.QQ in alcyon.Algebra.Polynomials' compat.jl)
        using ...Algebra: QQRat
        const QQ = QQRat
        # draw, draw_svg: bound by src/alcyon.jl (alcyon.Visualization, consolidation step 5)
        export Curve, Box2D, parametrization, is_proper, make_proper, is_there_point_at_infinity,
            compute_points, get_phi, get_assoc, get_box, topology, draw, draw_svg,
            isolated_points, point_at_infinity, poles, extreme_points, cusps, double_points,
            boundary_points, point_summary, example, mgcd
    end

    println("Using package Geometry.")
end # module
