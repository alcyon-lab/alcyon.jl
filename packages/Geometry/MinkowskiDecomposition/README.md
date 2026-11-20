# MinkowskiDecomposition

[Trailer video](https://www.youtube.com/watch?v=gtQhD3dtPXg)

Computation of all Minkowski decompositions of an integral polytope `P = {x : A x ≤ b}` (from
the rays of its type cone `U(A)_b`), the chamber complex and a visualization. Graduation
project (Bitirme Projesi) of **İsmail Tapan**, supervised by Zafeirakis Zafeirakopoulos,
Gebze Technical University, 2022–2023; upstream https://gitlab.com/ismltpn/minkowski-decomposition.
License: GPL-3.0 (`LICENSE` in this folder), which covers the code listed below.

## Where the code is (consolidation step 3, 2026)

The package is part of `alcyon.Geometry`; this folder keeps the non-code material.

| Was | Now |
|---|---|
| `src/MinkowskiDecompositionPolyhedra.jl`, `src/MinkowskiDecomposition.jl` | `packages/Geometry/minkowski_decomposition.jl` |
| `src/ChamberComplex.jl` | `packages/Geometry/chamber_complex.jl` |
| `src/Helpers.jl` | `packages/Geometry/polyhedra_backend.jl` (with the Polyhedra.jl backend of alcyon's polyhedra) |
| `test/runtests.jl` | `packages/Geometry/test/minkowski_decomposition.jl` |
| `gui.jl` | `packages/Geometry/scripts/minkowski_decomposition_gui.jl` |
| `benchmarks.jl`, `benchmark.out` | `packages/Geometry/benchmarks/minkowski_decomposition.{jl,out}` |
| `VisualizeDecomposition` method (GLMakie) | `ext/AlcyonGLMakieExt.jl` (loaded with `using GLMakie`) |
| `docs/`, `report/`, `presentations/`, `LICENSE` | here |

`alcyon.Geometry.MinkowskiDecomposition` is a deprecated alias module with the old API
(`CalculateSummands`, `ChamberComplex`, `VisualizeDecomposition`, `BuildPolyhedraPolytope`,
`CalculateSumOfSummands`, `DefaultLib`, ...). `docs/make.jl` builds the original Documenter
pages of the standalone package and is not adapted to alcyon.

## Usage

```julia
using alcyon
using alcyon.Geometry.MinkowskiDecomposition      # old API, Polyhedra.jl polyhedra
summands = CalculateSummands([1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0])   # optional lib, ignoreScaling

G = alcyon.Geometry                                # on alcyon's Polytope
hexagon = G.Polytope([[0, 0], [1, 0], [2, 1], [2, 2], [1, 2], [0, 1]])
G.indecomposable_summands(hexagon)                 # 3 segments and 2 triangles
sum(G.minkowski_decomposition(hexagon)) == hexagon
G.isdecomposable(G.Polytope([[0, 0], [1, 0], [0, 1]]))   # false
G.chamber_complex(hexagon)
```

`CalculateSummands` returns the summands given by the rays of `U(A)_b`, scaled (least squares,
`CalculateLambdas`) so that they sum to P together with point summands (translations);
`ignoreScaling = true` returns the unscaled ray summands.

## Fixed in alcyon

Every `CalculateSummands` call failed with `UndefKeywordError(:tol)` with Polyhedra.jl 0.9:
`GetEnclosingHyperPlaneIndices` called `Polyhedra.in(face, hyperplane)` without `tol`, which
Polyhedra.jl needs when the coefficient types differ (Rational vertices, Int hyperplanes).
Fixed in consolidation step 3 (the tolerance is passed).
