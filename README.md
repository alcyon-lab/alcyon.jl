# alcyon.jl

Alcyon — the CAS for **A**lgebra, geometr**Y**, **C**ombinatorics, **O**ptimization and
**N**umber theory — is a computational system based on Julia.

**Documentation:** build it with `test/jl.sh --project=docs docs/make.jl` (or `makeDocs.jl`) and
open `docs/build/index.html`. It has a user guide (getting started, an overview of the modules,
the deprecated aliases), one page per module (what it is, how to use it, examples, credits, API),
a developer guide (contributing, testing, documentation and citations, the [credits](CREDITS.md),
the story of [how this repository was merged](merge.md), the [ToDo](ToDo.md) list) and the papers
cited inside the code (Citations by function, generated at build time, and the references).

## Overview

alcyon is one Julia package; its submodules (not standalone packages), one per mathematical
concept, are the folders of `src/`, and the module path follows the folder
(`src/Algebra/Polynomials` is `alcyon.Algebra.Polynomials`):

| Module | What it is | Page |
|---|---|---|
| `alcyon.Algebra` (+ `Polynomials`, `Polynomials.RootIsolation`) | algebraic structures (Nemo / AbstractAlgebra wrappers), rational generating functions; alcyon's polynomial types, the family `Polynomial{C,E,V}` (also with symbolic or negative exponents: `SparsePolynomial`) and its rational functions `RationalFunction{C,E,V}`; for symbolic exponents gcd, factorization, factored forms (irreducible, cyclotomic, generating-function) and functional decomposition (Watt's algorithms), sparse interpolation; real root isolation and bivariate solving (SLV, Milne, Descartes, Sturm, Vincent) | [algebra](docs/src/Algebra/index.md), [polynomials](docs/src/Algebra/Polynomials/index.md), [rootisolation](docs/src/Algebra/Polynomials/RootIsolation/index.md) |
| `alcyon.Arithmetic` | real algebraic numbers, continued fractions, exact intervals; symbolic values `Symbolic{D}` (elements of a domain with parameters) and expression utilities (the module `alcyon.Symbolic` was dissolved in 2026: these, and the piecewise structures in `alcyon.Functions`) | [arithmetic](docs/src/Arithmetic/index.md) |
| `alcyon.Functions` | piecewise (case) definitions: `Case`, `IndexSet`, `CaseCondition`, `Constraint`, `CaseValue` (the entries of `SymbolicMatrix`) | [functions](docs/src/Functions/index.md) |
| `alcyon.LinearAlgebra` (+ `SmithNormalForm`) | matrices, linear systems and their solution by Polyhedral Omega (`solve(::LinearSystem{ZZ,NN}; output)`, also Symbolics.jl output; with a symbolic right-hand side `solve(::LinearSystem{Symbolic{ZZ},NN}, values)`), exact rational linear algebra, the vendored Smith normal form (**the vendored SmithNormalForm is scheduled for removal; do not build new code on it**; see [ToDo.md](ToDo.md)) | [linearalgebra](docs/src/LinearAlgebra/index.md) |
| `alcyon.Geometry` (+ `Curves`) | points, cones (MacMahon lifting, elimination, generating functions), polyhedra and polytopes (Polyhedra.jl backend), lattice points and Brion's generating function of polytopes, complexes, fans, Minkowski decompositions, chamber complexes; parametric curves and their topology (PTOPO) | [geometry](docs/src/Geometry/index.md), [curves](docs/src/Geometry/Curves/index.md) |
| `alcyon.Combinatorics` | generating functions of polyhedra: sums of cone terms; LattE formats | [combinatorics](docs/src/Combinatorics/index.md) |
| `alcyon.Visualization` | drawing data, SVG; GLMakie figures (package extension) | [visualization](docs/src/Visualization/index.md) |
| `alcyon.Optimization` | integer optimization by Polyhedral Omega with an objective row, `solve(::LinearSystem{ZZ,NN}, f, values)` (also with a symbolic right-hand side, `LinearSystem{Symbolic{ZZ},NN}`) | [optimization](docs/src/Optimization/index.md) |
| `alcyon.AI` | machine learning (Flux) | [ai](docs/src/AI/index.md) |
| `alcyon.Citation` | cite your code inside your code (DBLP) | [citation](docs/src/Citation/index.md) |
| `alcyon.Certification` | a Lean proof of correctness of each result (`certify`, `verify`; the Lean project `lean/`, with Mathlib); so far `LinearAlgebra._rank` | [certification](docs/src/Certification/index.md) |
| `alcyon.MathData` | interface to math-data | [mathdata](docs/src/MathData/index.md) |
| `alcyon.ComputationGraphs` | computation graphs and their web editor (Genie, package extension) | [computationgraphs](docs/src/ComputationGraphs/index.md) |

## Layout

The module tree is replicated in top-level folders (the layout restructure of 2026; until then
every module was a folder `packages/<Concept>/` with its sources, tests, scripts and benchmarks):

| Folder | What it holds |
|---|---|
| `src/alcyon.jl`, `src/<M>/` | the root module, which includes the submodules in dependency order; the module file `src/<M>/<M>.jl` of `alcyon.<M>` with one lowercase (snake_case) `<topic>.jl` file per topic beside it, nested modules on the same pattern (`src/Algebra/Polynomials/RootIsolation/RootIsolation.jl`) |
| `test/<M>/` | the tests of each module (`test/<M>/runtests.jl`, run by `test/runtests.jl`); `test/` itself holds the runner, `toplevel.jl`, `layout.jl`, `integrity/` and the scripts `jl.sh`, `check_all.sh` |
| `docs/` | the documentation (`docs/make.jl`); the page of each module is `docs/src/<M>/index.md`, besides `docs/src/user-guide/` and `docs/src/developer-guide/` |
| `benchmarks/<M>/`, `scripts/<M>/` | code that is never loaded (benchmarks, demos, tools); it runs in alcyon's environment, `test/jl.sh --project=. <file>` |
| `ext/` | the package extensions (GLMakie, Genie) |
| `lean/` | the Lean project of alcyon.Certification (Mathlib): the specifications of alcyon's computations (`Alcyon/Spec/<M>.lean`) and the soundness theorems of their certificates (`Alcyon/Checker/<M>.lean`), the checkers as programs (`Alcyon/Compute/<M>.lean`, no Mathlib) and the compiled checker `alcyon-check` (`Main.lean`); run lake through `lean/lake.sh`, which keeps every cache inside `lean/` |
| `data/` | the datasets, by source, with the programs that generate them (`data/rootisolation/generators/`, `data/alcyon-lab-RootIsolation/generators/`) |

One package: one `Project.toml` and one `LICENSE`, at the root (no `*.toml`, `LICENSE`,
`.gitignore` or editor files below `src/`, `ext/`). `test/layout.jl` checks this. Who wrote
what: [CREDITS.md](CREDITS.md) and the header of every file.

## Checks

From the repository root (`test/jl.sh` runs Julia with a 6 GB memory cap and the package depot
inside the repository):

```sh
test/jl.sh --project=. -e 'using Pkg; Pkg.test()'      # the root suite (every module)
test/jl.sh test/integrity/runtests.jl                   # merge integrity (git only)
test/jl.sh --project=docs docs/make.jl                  # the documentation
test/check_all.sh                                       # all of the above, stopping at the first failure
```

## Deprecated aliases

Old module names kept as aliases (each docstring says so; the [deprecated aliases](docs/src/user-guide/deprecated.md)
page has the details); new code should use the current names:

| Deprecated | Use instead |
|---|---|
| `alcyon.Polyhedra` (with `Cone`, `Fan`) | `alcyon.Geometry` (`PolyhedralCone`, `PolyhedralFan`) |
| `alcyon.Geometry.PTOPO` | `alcyon.Geometry.Curves` (and `alcyon.Visualization` for `draw`, `draw_svg`) |
| `alcyon.Geometry.MinkowskiDecomposition` (and `VisualizeDecomposition`) | `alcyon.Geometry` (`minkowski_decomposition`, `CalculateSummands`, `chamber_complex`); `alcyon.Visualization` (`decomposition_drawing`, `visualize`) |
| `alcyon.Geometry.GFPolyhedraArithmetic` | `alcyon.Combinatorics`, `alcyon.Algebra.Polynomials` (sparse interpolation) |
| `alcyon.LinearAlgebra.MacmahonLifting`; `alcyon.SmithNormalForm` | `alcyon.Geometry`; `alcyon.LinearAlgebra.SmithNormalForm` |
| `alcyon.Algebra.count_lattice_points`, `alcyon.Algebra.latte_string`; Brion / lattice points / sparse-interpolation names re-exported by `alcyon.Combinatorics` | `alcyon.Geometry` (`count_lattice_points`, `generating_function(P)`, `tangent_cones`, `lattice_points`), `alcyon.Combinatorics.latte_string`, `alcyon.Algebra` (`count_monomials`, `laurent_polynomial`) |
| `alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility`; `alcyon.Arithmetic.signCount`, `serializeVector` | the operations of `alcyon.Algebra.Polynomials` (`sign_variations`, root bounds, ...) |
| `alcyon.Geometry.mgcd`, `alcyon.Geometry.PTOPO.QQ`; `alcyon.Combinatorics.AbstractComplex`, `PolyhedralComplex` | `alcyon.Algebra.Polynomials.mgcd`, `Rational{BigInt}`; `alcyon.Geometry` (`AbstractComplex`, `AbstractPolyhedralComplex`) |
| `alcyon.Functions.createValue` | `alcyon.Functions.createCaseValue` |
| `alcyon.Algebra.Polynomials.SLV`, `.Milne`, `.RootIsolationBranch` | `alcyon.Algebra.Polynomials`, `.RootIsolation`, `alcyon.Arithmetic` |
| `alcyon.ComputationGraphs.CompGraphEditor` | `alcyon.ComputationGraphs` |

Removed without an alias (2026): the Polyhedral Omega functions on `A, b` and the alias modules
of the upstream package names; Polyhedral Omega is `solve(LinearSystem{ZZ,NN}(A, b); output)`
(`alcyon.Combinatorics`), with an objective `solve(S, f, values)` (`alcyon.Optimization`), and
`solve(::LinearSystem{ZZ,NN})` now returns the generating function. The
[removed names](docs/src/user-guide/deprecated.md#Removed-names) are listed with their
replacements.
