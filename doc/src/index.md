# Alcyon

```@meta
CurrentModule = alcyon
```

Alcyon — the CAS for **A**lgebra, geometr**Y**, **C**ombinatorics, **O**ptimization and
**N**umber theory — is a computational system written in Julia. Although it does not reinvent
the wheel (Nemo, AbstractAlgebra, Polyhedra.jl and CDDLib are its backends), it is not bound by
decisions made decades ago: it makes a fresh start, with its own types for the mathematical
objects it works with.

Alcyon brings together work by several contributors and several repositories that were merged
into one package in 2026 (see [How this repository was merged](merge.md)); who wrote what is
recorded on the [Credits](credits.md) page and in the header of every source file.

## Overview

The package is organized by mathematical concept. Every subpackage in `packages/` is a
submodule of `alcyon` (not a standalone package); the module path follows the folder:
`packages/Algebra/Polynomials/RootIsolation` is `alcyon.Algebra.Polynomials.RootIsolation`.

| Module | What it is |
|---|---|
| [`alcyon.Symbolic`](symbolic.md) | symbolic scalars (`Value`), expression utilities, piecewise structures |
| [`alcyon.Algebra`](algebra.md) | algebraic structures (wrappers of Nemo / AbstractAlgebra), rational generating functions |
| [`alcyon.Algebra.Polynomials`](polynomials.md) | alcyon's polynomial types (dense univariate, sparse multivariate; Nemo / AbstractAlgebra backend), resultants and subresultants, sparse interpolation |
| [`alcyon.Algebra.Polynomials.RootIsolation`](rootisolation.md) | real root isolation (Descartes, Sturm, Vincent) and real solving of bivariate systems (SLV, Milne) |
| [`alcyon.Arithmetic`](arithmetic.md) | real algebraic numbers, continued fractions, exact intervals |
| [`alcyon.LinearAlgebra`](linearalgebra.md) | matrices, linear systems, the vendored `SmithNormalForm` |
| [`alcyon.Geometry`](geometry.md) | points, vertices, polyhedral cones, polyhedra and polytopes (Polyhedra.jl backend), fans, Minkowski decompositions and chamber complexes |
| [`alcyon.Geometry.Curves`](curves.md) | parametric curves and their topology (PTOPO); implicit curves |
| [`alcyon.Combinatorics`](combinatorics.md) | lattice points and generating functions of polyhedra, LattE formats |
| [`alcyon.Visualization`](visualization.md) | all visualization: drawing data of curves, polytopes, cones, fans, Minkowski decompositions; SVG output; interactive figures with GLMakie (package extension) |
| [`alcyon.Optimization`](optimization.md) | a skeleton |
| [`alcyon.AI`](ai.md) | machine learning (Flux): `Autoencoder2`, the method-selection experiment ("ML optimal method") |
| [`alcyon.Citation`](citation.md) | cite your code inside your code (DBLP) |
| [`alcyon.MathData`](mathdata.md) | interface to math-data (local data and the server API) |
| [`alcyon.ComputationGraphs`](computationgraphs.md) | computation graphs and their web editor (Genie, package extension) |

Old module names are kept as [deprecated aliases](deprecated.md).

## Installation and use

Alcyon is not registered. Clone the repository and instantiate its environment (Julia 1.12):

```sh
git clone <this repository> alcyon.jl
cd alcyon.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

```julia
using alcyon
G = alcyon.Geometry
sq = G.Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
G.f_vector(sq)                                           # [4, 4]
G.count_lattice_points(sq)                               # 4
x = alcyon.Algebra.Polynomials.polyvar(:x)
alcyon.Algebra.Polynomials.RootIsolation.descartes(x^2 - 2)   # two isolating intervals
```

Heavy plotting and web dependencies are package extensions: `using GLMakie` next to `alcyon`
enables interactive figures ([Visualization](visualization.md)), `using Genie` the computation
graph editor ([ComputationGraphs](computationgraphs.md)).

## Layout of the repository

- `src/alcyon.jl` — the package module: it includes the subpackages in dependency order.
- `packages/<Concept>/` — one folder per concept, on a standard layout: the module file
  `<Concept>.jl`, one lowercase `<topic>.jl` file per sub-concept, nested `<Subconcept>/`
  folders on the same pattern, `test/runtests.jl`, and `scripts/`, `benchmarks/`,
  `data_generators/` for code the module never loads. There are no `src/`
  folders and no `Project.toml`, `LICENSE`, `.gitignore` or editor files inside `packages/`
  (one package: one `Project.toml` and one `LICENSE`, at the root); `test/layout.jl` checks this.
- `ext/` — the package extensions `AlcyonGLMakieExt` and `AlcyonGenieExt`.
- `data/` — all datasets, by source.
- `doc/` — this documentation (`doc/make.jl`, sources in `doc/src/`).

## Tests and checks

Run every check from the repository root. `test/jl.sh` runs Julia with a 6 GB memory cap and
the package depot inside the repository (`.julia-depot/`, gitignored):

```sh
test/jl.sh --project=. -e 'using Pkg; Pkg.test()'      # the root suite (every subpackage)
test/jl.sh test/integrity/runtests.jl                   # merge integrity (git only)
test/jl.sh --project=packages/Geometry/alternatives/test packages/Geometry/alternatives/test/runtests.jl   # XLVII-47's alternative (own environment)
test/jl.sh --project=doc doc/make.jl                    # this documentation
test/check_all.sh                                       # all of the above, stopping at the first failure
```

Bugs in the original code that the consolidation did not fix are recorded as `@test_broken`
with a comment, so the suite shows the real state of the code.

## Contributing

See the [Contributor guidelines](contributorguidelines/contributorguidelines.md). Credit is
kept everywhere: when you add or merge code, add yourself to the header of the file and to
`CREDITS.md`. Cite the papers your code implements with `cite("DBLP:…")` inside the function
([Citation](citation.md)); the documentation lists them on the
[Citations by function](citations.md) page and in the [References](references.md).
