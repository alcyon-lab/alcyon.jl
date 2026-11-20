# alcyon.Geometry

Module file: `Geometry.jl`.

| File / folder | Contents |
|---|---|
| `points.jl`, `lines.jl`, `vertices.jl` | points, lines, vertices (were `Point.jl`, `Line.jl`, `Vertex.jl` until consolidation step 5) |
| `abstract_polyhedra.jl` | the abstract polyhedron type (was `AbstractPolyhedron.jl`) |
| `cones.jl` | polyhedral cones: `Ray`, `PolyhedralCone{T}`, `CombinationOfCones`; `flip`, `flip!`, `isforward`, `primitive`, `vrep_matrix`, `hrepresentation`, `issimplicial`, `ispointed`, `isfulldimensional`, `dim`, `x in cone`, `EliminateLastCoordinate`, `EliminateCoordinates`, `EnumerateFundamentalParallelepiped`, `generating_function` (a `RationalGeneratingFunction` of alcyon.Algebra, since step 4; also of a `CombinationOfCones`), `ComputeRationalFunction`, `ComputeRationalFunctionStr` (compatibility wrappers giving POGA's outputs), `substitute_cone` |
| `polyhedra_backend.jl` | the Polyhedra.jl backend: `DefaultLib`, coefficient types, conversion of representations; helpers on Polyhedra.jl cones (from MinkowskiDecomposition) |
| `polyhedra.jl` | `Polyhedron{T}`, `Polytope{T}` (`AbstractPolytope`): construction from H/V, lazy conversion, `vertices`, `rays`, `lines`, `inequalities`, `equations`, `hrepresentation`, `vrepresentation`, `dim`, `ambient_dimension`, `isbounded`, `ispointed`, `isempty`, `facets`, `nfacets`, `in`, `issubset`, `==`, `intersect`, Minkowski sum `+`, `translate`, dilation `λ * P`, `backend`, `library`; `Polyhedron(cone)`, `PolyhedralCone(P)` |
| `polytopes.jl` | `faces(P, k)`, `f_vector(P)` |
| `fans.jl` | `AbstractPolyhedralComplex`, `PolyhedralFan{T}`, `maximal_cones`, `normal_fan(P)` |
| `minkowski_decomposition.jl` | Minkowski decomposition (MinkowskiDecomposition): `CalculateSummands`, `minkowski_decomposition`, `indecomposable_summands`, `isdecomposable`; `VisualizeDecomposition` is deprecated and forwards to `alcyon.Visualization` (`decomposition_drawing`, `visualize`; the figure with `using GLMakie`) |
| `chamber_complex.jl` | `ChamberComplex` (Polyhedra.jl cones), `chamber_complex` (alcyon Polyhedra) |
| `Curves/` | nested module `alcyon.Geometry.Curves` (own README and tests): parametric curves and their topology (PTOPO: parametric curve topology; `ParametricCurves.jl`), implicit curves (`ImplicitCurves.jl`, placeholder). Their drawing (`draw`, `draw_svg`) is in `alcyon.Visualization` since step 5 |
| `compat.jl` | `alcyon.Polyhedra`, a deprecated alias module (included by `src/alcyon.jl`) |
| `MinkowskiDecomposition/` | non-code material of MinkowskiDecomposition: `README.md`, `LICENSE` (GPL-3.0), `docs/`, `report/`, `presentations/` |
| `alternatives/` | XLVII-47's alternative Minkowski decomposition / chamber complex (needs Oscar; not loaded; own README and tests) |
| `test/` | `runtests.jl` runs `cones.jl`, `polyhedra.jl`, `minkowski_decomposition.jl` and `Curves/test/runtests.jl` |
| `benchmarks/` | `minkowski_decomposition.jl` (and its output `.out`) |

Drawing all of these (polygons, faces, cones and fans clipped to a box, curves, Minkowski
decompositions; SVG output, GLMakie figures) is `alcyon.Visualization`
(`packages/Visualization`, consolidation step 5); İsmail Tapan's GLMakie GUI of the Minkowski
decomposition is `packages/Visualization/scripts/minkowski_decomposition_gui.jl`.

`alcyon.Geometry.GFPolyhedraArithmetic` is, since consolidation step 4, a deprecated alias module
of GFPolyhedraArithmetic, whose code moved to `alcyon.Combinatorics` (`packages/Combinatorics`)
and `alcyon.Algebra.Polynomials` (sparse interpolation); it is bound here by `src/alcyon.jl`.

`alcyon.Geometry.MinkowskiDecomposition` is a deprecated alias module that re-exports the old
API of the MinkowskiDecomposition package (`CalculateSummands`, `ChamberComplex`,
`VisualizeDecomposition`, `BuildPolyhedraPolytope`, `DefaultLib`, ...). `alcyon.Geometry.PTOPO`
is the deprecated alias module of the PTOPO port (now `Curves/`, and `alcyon.Visualization` for
`draw`, `draw_svg`).

## Cones

A `PolyhedralCone{T}` is `{apex + Σ λ_j rays[j] : λ_j ≥ 0, λ_j > 0 if openness[j]}` with a
sign; its rays are kept primitive and sorted (canonical form), so `==` and `hash` compare
cones by content. The entries may be numbers, `alcyon.Symbolic.Value` (a symbolic apex, as in
the MacMahon lifting with an objective) or Symbolics.jl `Num`. The H-representation
`{x : A x ≥ b}` (`e[i] == false`: strict) is optional and computed on demand: exactly for
full-dimensional simplicial cones, with the Polyhedra.jl backend for the other closed cones.
`alcyon.Polyhedra.Cone` is a deprecated alias of `PolyhedralCone`.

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
G.Polytope(p::Polyhedra.Polyhedron); G.backend(sq)           # to / from Polyhedra.jl
```

`PolyhedralCone` fits in: `Polyhedron(cone)` is the closed cone as a polyhedron,
`PolyhedralCone(P)` a polyhedron with one vertex as a cone, and both use the same backend.

## Minkowski decomposition and chamber complex

`CalculateSummands(A, b[, lib])` (İsmail Tapan) computes the Minkowski summands of the integral
full-dimensional polytope `{x : A x ≤ b}` from the rays of its type cone `U(A)_b`; it takes
matrices or a Polyhedra.jl polytope and returns Polyhedra.jl polytopes, or alcyon's `Polytope`
(`CalculateSummands(P::Polytope)`). `minkowski_decomposition(P)` returns polytopes whose sum is
P, `indecomposable_summands(P)` the indecomposable summands up to translation and dilation
(square: 2 segments; hexagon: 3 segments and 2 triangles; triangle: itself),
`isdecomposable(P)`. `ChamberComplex` / `chamber_complex` walk the chambers of the type cones
in the space of right-hand sides b. The report, presentations and Documenter docs of the
graduation project are in `MinkowskiDecomposition/`.

## Curves and PTOPO

`alcyon.Geometry.Curves` (`Curves/`, since consolidation step 4): `Curve` (= `ParametricCurve`)
is a rational parametric curve `t -> (p_i(t)/q_i(t))_i`, made proper on construction
(`parametrization`); the PTOPO port (parametric curve topology; Christina Katsamaki) computes
the topology of plane curves (`topology`, ...; drawn by `alcyon.Visualization.draw`);
`ImplicitCurve` is a placeholder for implicit curves. `alcyon.Geometry` re-exports the curve
names; `alcyon.Geometry.PTOPO` is a deprecated alias module. See `Curves/README.md`.

## Credits

- **İsmail Tapan**: `Ray`, the canonical cone, combinations of cones, elimination, fundamental
  parallelepipeds, rational generating functions, substitution, from POGA
  (https://github.com/ismltpn/POGA, MIT License) and its `symbolic.jl` branch (POGASymbolic).
  POGA is the finished version of the Polyhedral Omega prototype of Zafeirakis
  Zafeirakopoulos (2023).
- **İsmail Tapan**: MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition,
  GPL-3.0; graduation project at Gebze Technical University supervised by Zafeirakis
  Zafeirakopoulos, 2022–2023): `minkowski_decomposition.jl`, `chamber_complex.jl`, the helpers
  in `polyhedra_backend.jl`, the GUI, benchmarks and tests. These files are under the GPL-3.0
  (`MinkowskiDecomposition/LICENSE`).
- **Zafeirakis Zafeirakopoulos**: `Point`, `Line`, `Vertex`, alcyon's original `Cone` and
  `Ray` (H-representation, cone properties, `flip!`), the `Polyhedron`, `Polytope`,
  `PolyhedralFan` skeletons and `normal_fan` stub, `alcyon.Polyhedra`, 2021; docstrings by Sena
  Erdoğan.
- **Christina Katsamaki**: PTOPO (Maple), https://github.com/zafeirakopoulos/PTOPO, ported to
  Julia in 2026: `Curves/` (parametric curve topology).
- **XLVII-47** (email mucahitucer): the alternative implementation in `alternatives/`.
- Subpackages: see their READMEs and `CREDITS.md`.
- Reorganized in consolidation step 1 (2026): `cones.jl` merges the cone code of POGA,
  POGASymbolic and alcyon (see its header and the "from ..." comments).
- Reorganized in consolidation step 3 (2026): the Polyhedron / Polytope / fan content, the
  Polyhedra.jl backend, MinkowskiDecomposition and PTOPO as topic files of alcyon.Geometry
  (each file's header lists the origin of its code).
- Consolidation step 5 (2026): the drawing (PTOPO's `draw`, `VisualizeDecomposition`, the GUI)
  moved to `alcyon.Visualization`; `Point.jl`, `Line.jl`, `Vertex.jl`, `AbstractPolyhedron.jl`
  renamed to lowercase topic files.
