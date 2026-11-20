# alcyon.jl
Alcyon - the CAS for Algebra, geometrY, Combinatorics, Optimization, and Number theory 

alcyon is a computational system for algebra, combinatorics, geometry, number theory and optimization.
It is based on JuliaLang.

## Overview

The subpackages in `packages/` are submodules of `alcyon` (not standalone packages), one per
mathematical concept:

| Module | What it is |
|---|---|
| `alcyon.Symbolic` | symbolic scalars (`Value`), expression utilities, piecewise structures |
| `alcyon.Algebra` | algebraic structures (wrappers of Nemo / AbstractAlgebra), rational generating functions; `Algebra.Polynomials` (alcyon's polynomial types, sparse interpolation) and `Algebra.Polynomials.RootIsolation` (real root isolation, bivariate solving: SLV, Milne, Descartes, Sturm, Vincent) |
| `alcyon.Arithmetic` | real algebraic numbers, continued fractions, exact intervals |
| `alcyon.Geometry` | points, vertices, polyhedral cones, polyhedra and polytopes (Polyhedra.jl backend), fans, Minkowski decompositions and chamber complexes; `Geometry.Curves` (parametric curves and their topology, PTOPO; implicit curves) |
| `alcyon.LinearAlgebra` | linear systems, Polyhedral Omega (`PolyhedralOmega`, `POGASymbolic`), the vendored `SmithNormalForm` |
| `alcyon.Combinatorics` | lattice points and generating functions of polyhedra, LattE formats |
| `alcyon.Visualization` | all visualization: drawing data of curves, polytopes, cones, fans, Minkowski decompositions; SVG output; interactive figures with `using GLMakie` (package extension) |
| `alcyon.Optimization` | a skeleton |
| `alcyon.Citation` | cite your code inside your code (DBLP) |
| `alcyon.MathData` | interface to math-data (local data and the server API) |
| `alcyon.ComputationGraphs` | computation graphs and their web editor (`using Genie`, package extension) |
| `alcyon.AI` | machine learning (Flux): `Autoencoder2`, the ML optimal method experiment |

The documentation is built from `doc/` with `makeDocs.jl` (Documenter); until it covers every
subpackage, each `packages/<X>/README.md` describes its module. Who wrote what: `CREDITS.md`
(and the header of every file).

## Layout

Module paths follow folders: `packages/<Area>/.../<X>` is the submodule `alcyon.<Area>....<X>`
(e.g. `packages/Algebra/Polynomials/RootIsolation` is `alcyon.Algebra.Polynomials.RootIsolation`).
A folder holds its module file `<X>.jl`, one file per topic (lowercase, e.g.
`packages/Geometry/cones.jl`), nested submodule folders on the same pattern, its tests in
`test/runtests.jl`, and `scripts/`, `benchmarks/`, `data_generators/` (the data itself is in
`data/`), `archive/` for code that is never loaded. There are no `src/` folders and no
`Project.toml` inside `packages/` (except the environment of scripts, benchmarks, archives or
of a test suite that needs packages alcyon does not depend on); `src/` holds only
`src/alcyon.jl`, `ext/` the package extensions (`AlcyonGLMakieExt`, `AlcyonGenieExt`).
`test/layout.jl` checks all this. Every subpackage's `test/runtests.jl` is run by the root
suite:

```sh
test/jl.sh --project=. -e 'using Pkg; Pkg.test()'      # the root suite (every subpackage)
test/jl.sh test/integrity/runtests.jl                   # merge integrity (git only)
test/jl.sh --project=packages/Geometry/alternatives/test packages/Geometry/alternatives/test/runtests.jl   # XLVII-47's alternative (own environment)
```

## Deprecated aliases

Old module names kept as aliases (each docstring says so); new code should use the current
names:

| Deprecated | Use instead |
|---|---|
| `alcyon.Symbolics` | `alcyon.Symbolic` |
| `alcyon.Polyhedra` (with `Cone`, `Fan`) | `alcyon.Geometry` (`PolyhedralCone`, `PolyhedralFan`) |
| `alcyon.Geometry.PTOPO` | `alcyon.Geometry.Curves` (and `alcyon.Visualization` for `draw`, `draw_svg`) |
| `alcyon.Geometry.MinkowskiDecomposition` (and `VisualizeDecomposition`) | `alcyon.Geometry` (`minkowski_decomposition`, `CalculateSummands`, `chamber_complex`); `alcyon.Visualization` (`decomposition_drawing`, `visualize`) |
| `alcyon.Geometry.GFPolyhedraArithmetic` | `alcyon.Combinatorics`, `alcyon.Algebra.Polynomials` (sparse interpolation) |
| `alcyon.LinearAlgebra.POGA` | `alcyon.LinearAlgebra` (`PolyhedralOmega`, `polyhedral_omega`), `alcyon.Geometry` (cones) |
| `alcyon.Algebra.Polynomials.SLV`, `.Milne`, `.RootIsolationBranch` | `alcyon.Algebra.Polynomials`, `.RootIsolation`, `alcyon.Arithmetic` |
| `alcyon.ComputationGraphs.CompGraphEditor` | `alcyon.ComputationGraphs` |
