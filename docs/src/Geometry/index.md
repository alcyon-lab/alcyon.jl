# Geometry

```@meta
CurrentModule = alcyon.Geometry
```

`alcyon.Geometry` (`src/Geometry/`) holds the polyhedral geometry of alcyon: points,
vertices, polyhedral cones, polyhedra and polytopes (on a Polyhedra.jl backend), the lattice
points of polytopes and their generating function (Brion's theorem), complexes and fans,
chamber complexes of matrices, type cones and Minkowski decompositions of polytopes. Curves are the nested module
[`alcyon.Geometry.Curves`](Curves/index.md).

| File / folder | Contents |
|---|---|
| `points.jl`, `lines.jl` | [`AbstractPoint`](@ref) with its two types [`Point`](@ref) and [`Vertex`](@ref) (`+`, `-` on both), [`AbstractLine`](@ref), [`Line`](@ref) (were `Point.jl`, `Line.jl`, `Vertex.jl` until consolidation step 5; `Vertex` moved from `vertices.jl` to `points.jl`, and the abstract types from the module file, in the concept-placement pass) |
| `abstract_polyhedra.jl` | [`AbstractPolyhedron`](@ref), the root of the polyhedra hierarchy (was `AbstractPolyhedron.jl`) |
| `fourier_motzkin.jl` | Fourier–Motzkin elimination, exact over the rationals with strict and non-strict inequalities: [`fourier_motzkin`](@ref) (the projection of `A x ≥ b` that eliminates some variables) and [`fourier_motzkin_feasible`](@ref) (2026; used for the consistency of the guards of the parametric elimination) |
| `cones.jl` | polyhedral cones: [`Ray`](@ref), [`PolyhedralCone`](@ref), [`CombinationOfCones`](@ref); [`flip`](@ref), [`flip!`](@ref), [`isforward`](@ref), [`primitive`](@ref), [`vrep_matrix`](@ref), [`hrepresentation`](@ref), [`issimplicial`](@ref), [`ispointed`](@ref), [`isfulldimensional`](@ref), [`dim`](@ref), `x in cone`, [`MacmahonLifting`](@ref) (moved here from alcyon.LinearAlgebra in the concept-placement pass), [`EliminateLastCoordinate`](@ref), [`EliminateCoordinates`](@ref), the parametric elimination for symbolic apex entries ([`ParametricCombinationOfCones`](@ref), [`parametric_eliminate_coordinates`](@ref), [`substitute_combination`](@ref), [`consistent_guards`](@ref): the guards as a linear system, decided by Fourier–Motzkin; 2026, a symbolic right-hand side of Polyhedral Omega), [`EnumerateFundamentalParallelepiped`](@ref), [`generating_function`](@ref) (a `RationalGeneratingFunction` of alcyon.Algebra, since step 4; also of a `CombinationOfCones`), [`cone_generating_functions`](@ref) (its conversions `to_fraction`, `to_expression`, `expression_string` of alcyon.Algebra replace the compatibility wrappers `ComputeRationalFunction`, `ComputeRationalFunctionStr`, removed in 2026), [`substitute_cone`](@ref); the helpers on cones given as Polyhedra.jl polyhedra of MinkowskiDecomposition (`SelectPointInsideCone`, `GetFacetsOfCone`, `GetFacetNormalsOfCone`, `CompareCones`, `IsInsideAnotherCone`, `IsInsideAnotherCone2`, `RaysOfFacets`; in `polyhedra_backend.jl` until the concept-placement pass); generic private helpers on Polyhedra.jl polyhedra of XLVII-47's algorithms (null space, ker(Aᵀ), membership, containment; clean-up of 2026) |
| `polyhedra_backend.jl` | the Polyhedra.jl backend: `DefaultLib`, coefficient types, conversion of representations; `BuildPolyhedraPolytope`, `BuildHyperPlanesAndHalfSpaces` (Polyhedra.jl polyhedra from `A x ≤ b`; from `minkowski_decomposition.jl` in the concept-placement pass) |
| `polyhedra.jl` | [`Polyhedron`](@ref), [`Polytope`](@ref) (`AbstractPolytope`): construction from H/V, lazy conversion, [`vertices`](@ref), [`rays`](@ref), [`lines`](@ref), [`inequalities`](@ref), [`equations`](@ref), `hrepresentation`, [`vrepresentation`](@ref), `dim`, [`ambient_dimension`](@ref), [`isbounded`](@ref), `ispointed`, `isempty`, [`facets`](@ref), [`nfacets`](@ref), `in`, `issubset`, `==`, `intersect`, Minkowski sum `+`, [`translate`](@ref), dilation `λ * P`, [`box`](@ref)`(lo, hi)` (the axis-parallel box as a `Polytope`; from `alcyon.Visualization` in the concept-placement pass), [`backend`](@ref), [`library`](@ref); `Polyhedron(cone)`, `PolyhedralCone(P)` |
| `polytopes.jl` | [`faces`](@ref)`(P, k)`, [`f_vector`](@ref)`(P)`, [`tangent_cones`](@ref)`(P)` (the cones at the vertices; from alcyon.Combinatorics in the concept-placement pass) |
| `lattice_points.jl` | the generating function [`generating_function`](@ref)`(P::Polytope)` (Brion's theorem: the sum of the generating functions of the tangent cones), [`hypercube_generating_function`](@ref), [`hypercube_brion`](@ref); [`lattice_points`](@ref)`(P)` (enumeration), [`count_lattice_points`](@ref)`(P; method = :brion / :interpolation / :enumeration)` and `count_lattice_points(f)` of a generating function (its value at 1). Until the concept-placement pass `packages/Combinatorics/lattice_points.jl` and `generating_functions.jl` (`count_lattice_points(f)`: alcyon.Algebra); alcyon.Combinatorics re-exports these names |
| `complexes.jl` | [`AbstractComplex`](@ref) and [`AbstractPolyhedralComplex`](@ref)` <: AbstractComplex` (moved here in the concept-placement pass from `packages/Combinatorics/complexes.jl` and `fans.jl`; `alcyon.Combinatorics` keeps the names `AbstractComplex` and `PolyhedralComplex`) |
| `fans.jl` | [`PolyhedralFan`](@ref)` <: AbstractPolyhedralComplex`, [`maximal_cones`](@ref), [`normal_fan`](@ref)`(P)` |
| `chamber_complex.jl` | the chamber complex of a matrix A (its own topic, loaded before the type cones, which are built on it): U(A) (`BuildUACone`, with `GetRaysOfKernel`, `BuildOrthantCone`; XLVII-47's `createU`), the basis cones and the chamber of b (`_chamber_of`: from the vertices of `{x : A x ≤ b}`, İsmail Tapan's algorithm of `BuildUAb`, with `GetAllFacesOfPolytope`, `GetEnclosingHyperPlaneIndices`; or as the intersection of the basis cones containing b, XLVII-47); [`ChamberComplex`](@ref) (Polyhedra.jl cones), [`chamber_complex`](@ref) (alcyon Polyhedra) with `method = :walk` (MinkowskiDecomposition, the default) and `method = :subsets` (XLVII-47) |
| `type_cones.jl` | the type cone U(A)_b of the polytope `{x : A x ≤ b}`, a cone in the space of right-hand sides b, defined through the chamber of b of `chamber_complex.jl` (MinkowskiDecomposition; gathered in the concept-placement pass from `minkowski_decomposition.jl` and `chamber_complex.jl`, whose U(A) and helpers went back to `chamber_complex.jl` in the layout restructure of 2026): `BuildUAb` (the type cone), `BuildCleanUAb` (without the rays that only translate); the type cone from the normal fan (XLVII-47) and the choice among the ways to compute the type cone (`method = :type_cone / :normal_fan / :chamber`) |
| `minkowski_decomposition.jl` | Minkowski decomposition (MinkowskiDecomposition): [`CalculateSummands`](@ref), [`minkowski_decomposition`](@ref), [`indecomposable_summands`](@ref), [`isdecomposable`](@ref); [`VisualizeDecomposition`](@ref) is deprecated and forwards to [`alcyon.Visualization`](../Visualization/index.md) (`decomposition_drawing`, `visualize`; the figure with `using GLMakie`) |
| `Curves/` | nested module [`alcyon.Geometry.Curves`](Curves/index.md): parametric curves and their topology (PTOPO: parametric curve topology; `parametric_curves.jl`), implicit curves (`implicit_curves.jl`, placeholder). Their drawing (`draw`, `draw_svg`) is in `alcyon.Visualization` since step 5 |
| `compat.jl` | `alcyon.Polyhedra`, a deprecated alias module (included by `src/alcyon.jl`), see [Deprecated aliases](../user-guide/deprecated.md) |
| `test/Geometry/` | `runtests.jl` runs `points.jl`, `lines.jl`, `cones.jl`, `polyhedra.jl`, `lattice_points.jl`, `chamber_complex.jl`, `minkowski_decomposition.jl`, `compat.jl` (the deprecated alias module `alcyon.Polyhedra`) and `Curves/runtests.jl`; `points.jl`, `lines.jl` and `compat.jl` were the root `test/core/geometry.jl` and `test/core/polyhedra.jl` until the concept-placement pass |
| `benchmarks/Geometry/` | `minkowski_decomposition.jl` (and its output `.out`); `minkowski_methods.jl` (the methods of `minkowski_decomposition` and `chamber_complex` on examples too large for the test suite: the 10-dimensional test polytope, a pentagon's chamber complex) |

Drawing all of these (polygons, faces, cones and fans clipped to a box, curves, Minkowski
decompositions; SVG output, GLMakie figures) is [`alcyon.Visualization`](../Visualization/index.md)
(`src/Visualization`, consolidation step 5); İsmail Tapan's GLMakie GUI of the Minkowski
decomposition is `scripts/Visualization/minkowski_decomposition_gui.jl`.

`alcyon.Geometry.GFPolyhedraArithmetic` is, since consolidation step 4, a deprecated alias module
of GFPolyhedraArithmetic, whose code moved to [`alcyon.Combinatorics`](../Combinatorics/index.md) and
[`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md) (sparse interpolation); it is bound here by
`src/alcyon.jl`. `alcyon.Geometry.MinkowskiDecomposition` is a deprecated alias module that
re-exports the old API of the MinkowskiDecomposition package (`CalculateSummands`,
`ChamberComplex`, `VisualizeDecomposition`, `BuildPolyhedraPolytope`, `DefaultLib`, ...).
`alcyon.Geometry.PTOPO` is the deprecated alias module of the PTOPO port (now `Curves/`, and
`alcyon.Visualization` for `draw`, `draw_svg`).

## Cones

A `PolyhedralCone{T}` is `{apex + Σ λ_j rays[j] : λ_j ≥ 0, λ_j > 0 if openness[j]}` with a
sign; its rays are kept primitive and sorted (canonical form), so `==` and `hash` compare
cones by content. The entries may be numbers, `alcyon.Arithmetic.Symbolic` values (a symbolic apex, as in
the MacMahon lifting with an objective) or Symbolics.jl `Num`. The H-representation
`{x : A x ≥ b}` (`e[i] == false`: strict) is optional and computed on demand: exactly for
full-dimensional simplicial cones, with the Polyhedra.jl backend for the other closed cones.
`alcyon.Polyhedra.Cone` is a deprecated alias of `PolyhedralCone`. The MacMahon lifting of a
linear system, the elimination of coordinates and the enumeration of fundamental
parallelepipeds are the steps of Polyhedral Omega [DBLP:journals/corr/BreuerZ15](@cite) on
cones; the algorithm itself is in [Linear algebra](../LinearAlgebra/index.md#Polyhedral-Omega). Symbolic
entries (`Symbolic` values or Symbolics.jl `Num`) are evaluated with `substitute_cone`.

```julia
using alcyon; G = alcyon.Geometry
C = G.PolyhedralCone([[1, 0], [1, 2]], [0, 0])
G.issimplicial(C), G.dim(C), [1, 1] in C
G.EnumerateFundamentalParallelepiped(C)       # the 2 lattice points of the parallelepiped
G.generating_function(C)                      # a RationalGeneratingFunction
```

## Polyhedra and polytopes

Design ("own types, Polyhedra.jl backend"): `Polyhedron{T}` and `Polytope{T}` store the
H-representation `{x : A x ≤ b, C x = d}` and/or the V-representation
`conv(vertices) + cone(rays) + span(lines)` as plain matrices and vectors, with `T =
Rational{BigInt}` for integer / rational data and `Float64` for floating-point data. The
missing representation is computed on first use by a Polyhedra.jl polyhedron of the library
`lib` and cached; computed representations are irredundant (implicit equations detected).
The library is selectable per object: `CDDLib.Library(:exact)` (`DefaultLib`) by default,
e.g. `CDDLib.Library(:float)` or `LRSLib.Library()` instead.

```julia
using alcyon; G = alcyon.Geometry
sq = G.Polytope([1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0])       # H; or G.Polytope([[0,0],[1,0],[0,1],[1,1]])
G.vertices(sq), G.inequalities(sq), G.f_vector(sq)          # 4 vertices, (A, b), [4, 4]
hexagon = sq + G.Polytope([[0, 0], [1, 1]])                  # Minkowski sum
[1//2, 1//2] in sq, issubset(sq, hexagon), sq ∩ (sq + [1//2, 1//2])
U = G.Polyhedron([[1, 0, 0]]; rays = [[1, 0, 0]], lines = [[0, 1, 0]])
G.hrepresentation(U)                                         # (A, b, C, d): x ≥ 1, z = 0
G.normal_fan(sq)                                             # 4 two-dimensional cones
G.indecomposable_summands(hexagon)                           # 3 segments and 2 triangles
p = G.backend(sq); G.Polytope(p) == sq                       # to / from Polyhedra.jl
```

`PolyhedralCone` fits in: `Polyhedron(cone)` is the closed cone as a polyhedron,
`PolyhedralCone(P)` a polyhedron with one vertex as a cone, and both use the same backend.

## Lattice points and generating functions of polytopes

The generating function `Σ_{x ∈ P ∩ Z^n} x^x` of a full-dimensional simple polytope is the sum
of the generating functions of its tangent cones (Brion's theorem; the poles cancel in the
sum), an `alcyon.Algebra.RationalGeneratingFunction`; its value at 1 is the number of lattice
points. Counting can also go through black-box sparse interpolation (the method of
GFPolyhedraArithmetic, `alcyon.Algebra.count_monomials`) or enumeration. These functions were
in [`alcyon.Combinatorics`](../Combinatorics/index.md) until the concept-placement pass (2026), which
still re-exports them.

```julia
using alcyon; G = alcyon.Geometry
P = G.Polytope([[0, 0], [3, 0], [0, 3], [3, 3]])
G.tangent_cones(P)                              # 4 simplicial cones
f = G.generating_function(P)                    # Brion: 4 vertex-cone terms
G.count_lattice_points(f)                       # 16
G.count_lattice_points(P; method = :interpolation)   # 16, by Berlekamp–Massey
alcyon.Algebra.laurent_polynomial(f)            # the 16 monomials, by sparse interpolation
```

## Chamber complex

The chamber complex of a matrix A ∈ Z^{m×d} (the rows: facet normals) lives in the space R^m of
right-hand sides b: it subdivides the cone U(A) of the b for which `A x ≤ b` is feasible into
cones, the chambers, b and b' being in the same chamber when they lie in the same basis cones
`C_S = {A t + s : s ≥ 0, s_i = 0 for i ∈ S}` (S a set of d rows: the b for which the rows S can
be tight at a point of `{x : A x ≤ b}`). Its full-dimensional chambers are the type cones
U(A)_b of the polytopes `{x : A x ≤ b}`, and it is their common refinement.
`chamber_complex(A)` computes it for a matrix, `chamber_complex(P)` for the integral facet
normals of a full-dimensional polytope; `ChamberComplex` is the same on Polyhedra.jl objects.
The keyword `method` chooses the algorithm:

| Call | Algorithm |
|---|---|
| `chamber_complex(A; method = :walk)` | the default: İsmail Tapan's walk from chamber to chamber across facets, each chamber computed from a point b of it as the chamber of b (from the vertices of `{x : A x ≤ b}`); top-dimensional chambers in R^m (one representative of each ray modulo the translations `A t`) |
| `chamber_complex(A; method = :subsets)` | XLVII-47: the intersections of all subsets of the basis cones, cut with ker(Aᵀ), keeping those whose rays give polytopes of positive dimension, and of each dimension the minimal ones: cells of every dimension, in ker(Aᵀ); up to 2^C(m, d) subsets, for small A only |

The top-dimensional cells of `:subsets` are the chambers of `:walk` projected onto ker(Aᵀ) along
the translations (checked in the tests for a square and a triangle).

The chamber of b (the chamber that has b in its relative interior) is the type cone U(A)_b of
the polytope `{x : A x ≤ b}`. `chamber_complex.jl` computes it in two ways, which give the same
cone (checked in the tests): from the vertices of the polytope (İsmail Tapan's algorithm: U(A)
cut by the conditions under which each vertex persists) and as the intersection of U(A) with
the basis cones containing b (XLVII-47). The chamber complex is its own topic: the type cones
of the Minkowski decomposition below are built on the chamber of b (`BuildUAb`, the default
`method = :type_cone`, and `method = :chamber`), not the other way round.

```julia
using alcyon; G = alcyon.Geometry
G.chamber_complex([-1 0; 0 -1; 1 0; 0 1])                     # the rectangles: one chamber in R^4
G.chamber_complex([-1 0; 0 -1; 1 0; 0 1]; method = :subsets)  # the chamber of the rectangles and its 2 walls
```

## Minkowski decomposition

`CalculateSummands(A, b[, lib])` (İsmail Tapan) computes the Minkowski summands of the integral
full-dimensional polytope `{x : A x ≤ b}` from the rays of its type cone `U(A)_b`; it takes
matrices or a Polyhedra.jl polytope and returns Polyhedra.jl polytopes, or alcyon's `Polytope`
(`CalculateSummands(P::Polytope)`). `minkowski_decomposition(P)` returns polytopes whose sum is
P, `indecomposable_summands(P)` the indecomposable summands up to translation and dilation
(square: 2 segments; hexagon: 3 segments and 2 triangles; triangle: itself),
`isdecomposable(P)`.

The keyword `method` chooses how the type cone is computed (all methods of
`minkowski_decomposition`, `indecomposable_summands`, `isdecomposable` and `CalculateSummands`
give the same summands: they compute the same type cone, whose rays are turned into summands in
the same way; the choice among the three constructions of the type cone is in `type_cones.jl`):

| Call | Algorithm |
|---|---|
| `minkowski_decomposition(P; method = :type_cone)` | the default: İsmail Tapan's `BuildUAb`, the chamber of b computed from the vertices: U(A) cut by the conditions under which each vertex of P persists |
| `minkowski_decomposition(P; method = :normal_fan)` | XLVII-47: the linear relations among b_1, …, b_m under which each face of P persists, one set per cone of the normal fan of P ([`normal_fan`](@ref)) |
| `minkowski_decomposition(P; method = :chamber)` | XLVII-47: the chamber of b in the [chamber complex](#Chamber-complex), U(A) ∩ the basis cones `{A t + s : s ≥ 0, s_i = 0 for i ∈ S}` (`\|S\| = d`) containing b; it goes through all C(m, d) subsets |

```julia
G.indecomposable_summands(hexagon; method = :normal_fan)   # the same 5 summands
```

This is the graduation project (Bitirme Projesi) of **İsmail Tapan**, supervised by Zafeirakis
Zafeirakopoulos, Gebze Technical University, 2022–2023 (upstream
https://gitlab.com/ismltpn/minkowski-decomposition; [trailer video](https://www.youtube.com/watch?v=gtQhD3dtPXg)).
Its report, presentations and the Documenter pages of the standalone package were merged
into `packages/Geometry/MinkowskiDecomposition/` and removed in the clean-up of 2026 (they are
not Julia code); they remain in the history of the merged repository (tag `merged-layout`; the
report's LaTeX uses the Gebze Technical University thesis template, © 2021 U. I. I. Derbashi; the presentations the GTU beamer style of
https://github.com/zafeirakopoulos/gtu-presentation). The report cites
the EuroCG 2016 paper "On the space of Minkowski summands of a convex polytope" (Emiris,
Karasoulou, Tzanaki, Zafeirakopoulos), which DBLP does not index, so it does not appear in the
[References](../references.md).

```julia
using alcyon
using alcyon.Geometry.MinkowskiDecomposition      # old API, Polyhedra.jl polyhedra
summands = CalculateSummands([1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0])   # optional lib, ignoreScaling

G = alcyon.Geometry                                # on alcyon's Polytope
hexagon = G.Polytope([[0, 0], [1, 0], [2, 1], [2, 2], [1, 2], [0, 1]])
G.indecomposable_summands(hexagon)                 # 3 segments and 2 triangles
sum(G.minkowski_decomposition(hexagon)) == hexagon
G.isdecomposable(G.Polytope([[0, 0], [1, 0], [0, 1]]))   # false
```

`CalculateSummands` returns the summands given by the rays of `U(A)_b`, scaled (least squares,
`CalculateLambdas`) so that they sum to P together with point summands (translations);
`ignoreScaling = true` returns the unscaled ray summands.

Fixed in alcyon: every `CalculateSummands` call failed with `UndefKeywordError(:tol)` with
Polyhedra.jl 0.9 (`GetEnclosingHyperPlaneIndices` called `Polyhedra.in(face, hyperplane)`
without `tol`, which Polyhedra.jl needs when the coefficient types differ: Rational vertices,
Int hyperplanes). Fixed in consolidation step 3 (the tolerance is passed).

Where the code of the standalone package is now:

| Was | Now |
|---|---|
| `src/MinkowskiDecompositionPolyhedra.jl`, `src/MinkowskiDecomposition.jl` | `src/Geometry/minkowski_decomposition.jl` (since the concept-placement pass: the type cones in `type_cones.jl`, `BuildPolyhedraPolytope` and `BuildHyperPlanesAndHalfSpaces` in `polyhedra_backend.jl`; since the layout restructure of 2026 U(A), its helpers and the algorithm of `BuildUAb` in `chamber_complex.jl`) |
| `src/ChamberComplex.jl` | `src/Geometry/chamber_complex.jl` (`BuildCleanUAb` in `type_cones.jl` since the concept-placement pass; its code is `_walk_chamber` of `chamber_complex.jl` since the layout restructure of 2026) |
| `src/Helpers.jl` | `src/Geometry/polyhedra_backend.jl` (the file, with the Polyhedra.jl backend of alcyon's polyhedra); its helpers on Polyhedra.jl cones are the last section of `src/Geometry/cones.jl` since the concept-placement pass |
| `test/runtests.jl` | `test/Geometry/minkowski_decomposition.jl` |
| `gui.jl` | `scripts/Visualization/minkowski_decomposition_gui.jl` |
| `benchmarks.jl`, `benchmark.out` | `benchmarks/Geometry/minkowski_decomposition.{jl,out}` |
| `VisualizeDecomposition` method (GLMakie) | `ext/AlcyonGLMakieExt.jl` (loaded with `using GLMakie`) |
| `docs/`, `report/`, `presentations/`, `LICENSE` | `packages/Geometry/MinkowskiDecomposition/` until the clean-up of 2026, then removed (in the history) |

### Alternative implementation (XLVII-47)

An earlier, independent implementation of the Minkowski decomposition of polytopes and of the
chamber complex, by **XLVII-47** (git name; email mucahitucer), from the `minkDecomp` branch of
alcyon-lab (2022; commit "MinkDecomp imp. added - ChamberComplex impl. added"), is merged into
alcyon.Geometry as the alternative methods above (clean-up of 2026: first in
`minkowski_alternatives.jl`, then folded into `type_cones.jl`, `chamber_complex.jl` and
`cones.jl`, next to the default methods).

| Upstream file | Now |
|---|---|
| `MinkowskiDecomposition.jl` (`createU`, `getFaces`, `getRelationForFace`, `createCone`, `computeSummand`, …) | `minkowski_decomposition(P; method = :normal_fan)`: `type_cones.jl` (`createU` in `chamber_complex.jl`) |
| `MinDecompChamber.jl` (`Chamber`, `find_Is`, …) | `minkowski_decomposition(P; method = :chamber)`: the chamber of b in `chamber_complex.jl`, chosen in `type_cones.jl` |
| `ChamberComplex.jl` (`ChamberComplex(A)`, `powerset_f`, `CheckR`, `last`, `issubseth`, `issubsetv`) | `chamber_complex(A; method = :subsets)`: `chamber_complex.jl` (`issubseth`, `issubsetv` in `cones.jl`) |
| `test/runtests.jl` (own environment `test/Project.toml`) | `test/Geometry/chamber_complex.jl` (its Minkowski decomposition tests in `test/Geometry/minkowski_decomposition.jl`), in the root suite (`test/minkowski_alternatives.jl` of the Geometry module folder after the port) |

Until then the files were in `packages/Geometry/alternatives/` and **not loaded by alcyon**:
`MinkowskiDecomposition.jl` and `MinDecompChamber.jl` needed Oscar (`normal_fan` of an Oscar
polyhedron, its cones and rays, `P.FACETS` as input), and `ChamberComplex.jl` defined
`Base.issubset` methods on Polyhedra.jl types (type piracy) and a `last` shadowing `Base.last`;
all three used AbstractAlgebra API that no longer exists (`MatrixSpace`, `right_kernel`,
`PolynomialRing`). The port keeps the algorithms and replaces: Oscar's normal fan by alcyon's
[`normal_fan`](@ref) (every cone of the fan is an intersection of maximal cones), Oscar's polytope
input by alcyon's `Polytope`, the polynomial ring of the relations by coefficient vectors,
Bijections.jl by row indices, Combinatorics.jl's `powerset` by `IterTools.subsets`,
AbstractAlgebra's kernel by `nullspacex`, the pirated `issubset` and `last` by private helpers,
`printf` by an `ArgumentError`; `computeSummand` is the same step as in `CalculateSummands`, and
the demo `main(i)` was dropped. Neither Oscar, Bijections nor Combinatorics.jl is needed.

History: the files were `src/MinkowskiDecomp/MinkowskiDecomposition.jl`,
`src/MinkowskiDecomp/MinDecompChamber.jl` and `src/ChamberComplex/ChamberComplex.jl` (moved
unchanged in consolidation step 3, 2026, to `packages/Geometry/alternatives/`; the first one was
`minkowski_alternatives.jl` after the port, with `git log --follow` showing its history up to
the commit that folded it into the concept files and removed it).

## Credits

- **İsmail Tapan**: `Ray`, the canonical cone, combinations of cones, elimination, fundamental
  parallelepipeds, rational generating functions, substitution, from his Polyhedral Omega
  implementation (https://github.com/ismltpn/POGA) and its Symbolics.jl version (the
  `symbolic.jl` branch). It is the finished version of the Polyhedral Omega prototype of
  Zafeirakis Zafeirakopoulos (2023).
- **İsmail Tapan**: MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition,
  graduation project at Gebze Technical University supervised by Zafeirakis
  Zafeirakopoulos, 2022–2023): `minkowski_decomposition.jl`, `chamber_complex.jl`, the helpers
  in `polyhedra_backend.jl`, the GUI, benchmarks and tests.
- **Zafeirakis Zafeirakopoulos**: `Point`, `Line`, `Vertex`, alcyon's original `Cone` and
  `Ray` (H-representation, cone properties, `flip!`), the `Polyhedron`, `Polytope`,
  `PolyhedralFan` skeletons and `normal_fan` stub, `alcyon.Polyhedra`, 2021; docstrings by Sena
  Erdoğan.
- **Christina Katsamaki**: PTOPO (Maple), https://github.com/zafeirakopoulos/PTOPO, ported to
  Julia in 2026: `Curves/` (parametric curve topology).
- **XLVII-47** (email mucahitucer): the alternative algorithms `method = :normal_fan`,
  `:chamber` (`type_cones.jl`, `chamber_complex.jl`) and `:subsets` (`chamber_complex.jl`).
- Reorganized in consolidation step 1 (2026): `cones.jl` merges the cone code of the
  Polyhedral Omega implementation, its Symbolics.jl version and alcyon (see its header and the
  "from ..." comments). Concept-placement pass (2026): `MacmahonLifting` (**İsmail Tapan**; its
  form with an objective row is used by the integer optimization of
  [`alcyon.Optimization`](../Optimization/index.md)) and the Num substitution of the
  Symbolics.jl version moved into `cones.jl`; `cone_generating_functions` is the cone loop of
  Polyhedral Omega.
- Reorganized in consolidation step 3 (2026): the Polyhedron / Polytope / fan content, the
  Polyhedra.jl backend, MinkowskiDecomposition and PTOPO as topic files of alcyon.Geometry
  (each file's header lists the origin of its code).
- Consolidation step 5 (2026): the drawing (PTOPO's `draw`, `VisualizeDecomposition`, the GUI)
  moved to `alcyon.Visualization`; `Point.jl`, `Line.jl`, `Vertex.jl`, `AbstractPolyhedron.jl`
  renamed to lowercase topic files.
- Concept-placement pass (2026): `Vertex` in `points.jl` with `Point` (both `<: AbstractPoint`);
  the complexes in `complexes.jl` (from alcyon.Combinatorics); the type cones of
  MinkowskiDecomposition in `type_cones.jl` (U(A), the chamber of b and their helpers in
  `chamber_complex.jl` since the layout restructure of 2026); its helpers on Polyhedra.jl cones in `cones.jl`;
  `box` (from alcyon.Visualization); the exact rank and conversions in alcyon.LinearAlgebra
  (`exact_linear_algebra.jl`), the primitive integer vector in alcyon.Arithmetic
  (`primitive_integer_vector`).

## API

```@docs
Main.alcyon.Geometry
```

```@autodocs
Modules = [Main.alcyon.Geometry]
Filter = t -> !(t isa Module)
```
