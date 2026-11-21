# alcyon.jl

Alcyon — the CAS for **A**lgebra, geometr**Y**, **C**ombinatorics, **O**ptimization and
**N**umber theory — is a computational system based on Julia.

**Documentation:** build it with `test/jl.sh --project=doc doc/make.jl` (or `makeDocs.jl`) and
open `doc/build/index.html`. It has one page per subpackage (what it is, how to use it, examples,
credits, API), the papers cited inside the code ([Citations by function](doc/src/citations.md)
and the references), the [credits](CREDITS.md) and the story of
[how this repository was merged](merge.md).

## Overview

The subpackages in `packages/` are submodules of `alcyon` (not standalone packages), one per
mathematical concept; the module path follows the folder (`packages/Algebra/Polynomials` is
`alcyon.Algebra.Polynomials`):

| Module | What it is | Page |
|---|---|---|
| `alcyon.Symbolic` | symbolic scalars, expression utilities, piecewise structures | [symbolic](doc/src/symbolic.md) |
| `alcyon.Algebra` (+ `Polynomials`, `Polynomials.RootIsolation`) | algebraic structures (Nemo / AbstractAlgebra wrappers), rational generating functions; alcyon's polynomial types, sparse interpolation; real root isolation and bivariate solving (SLV, Milne, Descartes, Sturm, Vincent) | [algebra](doc/src/algebra.md), [polynomials](doc/src/polynomials.md), [rootisolation](doc/src/rootisolation.md) |
| `alcyon.Arithmetic` | real algebraic numbers, continued fractions, exact intervals | [arithmetic](doc/src/arithmetic.md) |
| `alcyon.LinearAlgebra` (+ `SmithNormalForm`) | matrices, linear systems, exact rational linear algebra, the vendored Smith normal form (**the vendored SmithNormalForm is scheduled for removal; do not build new code on it**; see [ToDo.md](ToDo.md)) | [linearalgebra](doc/src/linearalgebra.md) |
| `alcyon.Geometry` (+ `Curves`) | points, cones (MacMahon lifting, elimination, generating functions), polyhedra and polytopes (Polyhedra.jl backend), lattice points and Brion's generating function of polytopes, complexes, fans, Minkowski decompositions, chamber complexes; parametric curves and their topology (PTOPO) | [geometry](doc/src/geometry.md), [curves](doc/src/curves.md) |
| `alcyon.Combinatorics` | generating functions of polyhedra: Polyhedral Omega (POGA, with Symbolics.jl output), sums of cone terms; LattE formats | [combinatorics](doc/src/combinatorics.md) |
| `alcyon.Visualization` | drawing data, SVG; GLMakie figures (package extension) | [visualization](doc/src/visualization.md) |
| `alcyon.Optimization` | a skeleton | [optimization](doc/src/optimization.md) |
| `alcyon.AI` | machine learning (Flux) | [ai](doc/src/ai.md) |
| `alcyon.Citation` | cite your code inside your code (DBLP) | [citation](doc/src/citation.md) |
| `alcyon.MathData` | interface to math-data | [mathdata](doc/src/mathdata.md) |
| `alcyon.ComputationGraphs` | computation graphs and their web editor (Genie, package extension) | [computationgraphs](doc/src/computationgraphs.md) |

Every subpackage folder holds its module file `<X>.jl`, one file per topic, nested submodule
folders, `test/runtests.jl`, and `scripts/`, `benchmarks/`, `data_generators/` for code that
is never loaded (no `Project.toml`, `LICENSE`, `.gitignore` or editor files there: one
package, one `Project.toml` and one `LICENSE`, at the root); `src/` holds only `src/alcyon.jl`, `ext/` the package extensions,
`data/` the datasets. `test/layout.jl` checks this. Who wrote what: [CREDITS.md](CREDITS.md) and
the header of every file.

## Checks

From the repository root (`test/jl.sh` runs Julia with a 6 GB memory cap and the package depot
inside the repository):

```sh
test/jl.sh --project=. -e 'using Pkg; Pkg.test()'      # the root suite (every subpackage)
test/jl.sh test/integrity/runtests.jl                   # merge integrity (git only)
test/jl.sh --project=packages/Geometry/alternatives/test packages/Geometry/alternatives/test/runtests.jl   # XLVII-47's alternative (own environment)
test/jl.sh --project=doc doc/make.jl                    # the documentation
test/check_all.sh                                       # all of the above, stopping at the first failure
```

## Deprecated aliases

Old module names kept as aliases (each docstring says so; the [deprecated aliases](doc/src/deprecated.md)
page has the details); new code should use the current names:

| Deprecated | Use instead |
|---|---|
| `alcyon.Symbolics` | `alcyon.Symbolic` |
| `alcyon.Polyhedra` (with `Cone`, `Fan`) | `alcyon.Geometry` (`PolyhedralCone`, `PolyhedralFan`) |
| `alcyon.Geometry.PTOPO` | `alcyon.Geometry.Curves` (and `alcyon.Visualization` for `draw`, `draw_svg`) |
| `alcyon.Geometry.MinkowskiDecomposition` (and `VisualizeDecomposition`) | `alcyon.Geometry` (`minkowski_decomposition`, `CalculateSummands`, `chamber_complex`); `alcyon.Visualization` (`decomposition_drawing`, `visualize`) |
| `alcyon.Geometry.GFPolyhedraArithmetic` | `alcyon.Combinatorics`, `alcyon.Algebra.Polynomials` (sparse interpolation) |
| `alcyon.LinearAlgebra.POGA` | `alcyon.Combinatorics` (`PolyhedralOmega`, `polyhedral_omega`), `alcyon.Geometry` (cones, `MacmahonLifting`) |
| `alcyon.LinearAlgebra.POGASymbolic` | `alcyon.Combinatorics.PolyhedralOmega(A, b; output = :symbolics)`, `alcyon.Algebra.CallableRationalFunction` |
| `alcyon.LinearAlgebra.PolyhedralOmega`, `.polyhedral_omega`, `.MacmahonLifting`; `alcyon.SmithNormalForm` | `alcyon.Combinatorics`, `alcyon.Geometry`; `alcyon.LinearAlgebra.SmithNormalForm` |
| `alcyon.Algebra.count_lattice_points`, `alcyon.Algebra.latte_string`; Brion / lattice points / sparse-interpolation names re-exported by `alcyon.Combinatorics` | `alcyon.Geometry` (`count_lattice_points`, `generating_function(P)`, `tangent_cones`, `lattice_points`), `alcyon.Combinatorics.latte_string`, `alcyon.Algebra` (`count_monomials`, `laurent_polynomial`) |
| `alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility`; `alcyon.Arithmetic.signCount`, `serializeVector` | the operations of `alcyon.Algebra.Polynomials` (`sign_variations`, root bounds, ...) |
| `alcyon.Geometry.mgcd`, `alcyon.Geometry.PTOPO.QQ`; `alcyon.Combinatorics.AbstractComplex`, `PolyhedralComplex` | `alcyon.Algebra.Polynomials.mgcd`, `alcyon.Algebra.QQRat`; `alcyon.Geometry` (`AbstractComplex`, `AbstractPolyhedralComplex`) |
| `alcyon.Symbolic.createValue` | `alcyon.Symbolic.createCaseValue` |
| `alcyon.Algebra.Polynomials.SLV`, `.Milne`, `.RootIsolationBranch` | `alcyon.Algebra.Polynomials`, `.RootIsolation`, `alcyon.Arithmetic` |
| `alcyon.ComputationGraphs.CompGraphEditor` | `alcyon.ComputationGraphs` |
