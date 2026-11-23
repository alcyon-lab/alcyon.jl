# Modules

Alcyon is organized by mathematical concept. Every module is a submodule of `alcyon` (not a
standalone package), and the module path follows the folder of its sources: the module
`alcyon.Algebra.Polynomials.RootIsolation` is the folder `src/Algebra/Polynomials/RootIsolation/`,
its tests are in `test/Algebra/Polynomials/RootIsolation/` and its page is
`docs/src/Algebra/Polynomials/RootIsolation/index.md`. Each page says what the module is, how to
use it, with examples, who wrote it, and documents its functions (the API).

## Mathematics

| Module | What it is |
|---|---|
| [`alcyon.Algebra`](../Algebra/index.md) | algebraic structures (wrappers of Nemo / AbstractAlgebra), rational generating functions |
| [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md) | alcyon's polynomial types (dense univariate, sparse multivariate; Nemo / AbstractAlgebra backend), resultants and subresultants, sparse interpolation |
| [`alcyon.Algebra.Polynomials.RootIsolation`](../Algebra/Polynomials/RootIsolation/index.md) | real root isolation (Descartes, Sturm, Vincent) and real solving of bivariate systems (SLV, Milne) |
| [`alcyon.Arithmetic`](../Arithmetic/index.md) | real algebraic numbers, continued fractions, exact intervals; symbolic values `Symbolic{D}` (with parameters) and expression utilities (from `alcyon.Symbolic`, dissolved in 2026) |
| [`alcyon.Functions`](../Functions/index.md) | piecewise (case) definitions: `Case`, `IndexSet`, `CaseCondition`, `Constraint`, `CaseValue` (2026; from `alcyon.Symbolic`) |
| [`alcyon.LinearAlgebra`](../LinearAlgebra/index.md) | matrices, linear systems and their solution by Polyhedral Omega (`solve`; also with a symbolic right-hand side), `SymbolicMatrix`, exact rational linear algebra, the vendored `SmithNormalForm` (scheduled for removal) |
| [`alcyon.Geometry`](../Geometry/index.md) | points, vertices, polyhedral cones, polyhedra and polytopes (Polyhedra.jl backend), lattice points and Brion's generating function, fans, chamber complexes, type cones and Minkowski decompositions |
| [`alcyon.Geometry.Curves`](../Geometry/Curves/index.md) | parametric curves and their topology (PTOPO); implicit curves |
| [`alcyon.Combinatorics`](../Combinatorics/index.md) | generating functions of polyhedra: sums of cone terms; LattE formats |
| [`alcyon.Optimization`](../Optimization/index.md) | integer optimization by Polyhedral Omega with an objective row, `solve(::LinearSystem{ZZ,NN}, f, values)` (also with a symbolic right-hand side) |

## Visualization, data and tools

| Module | What it is |
|---|---|
| [`alcyon.Visualization`](../Visualization/index.md) | all visualization: drawing data of curves, polytopes, cones, fans, Minkowski decompositions; SVG output; interactive figures with GLMakie (package extension) |
| [`alcyon.AI`](../AI/index.md) | machine learning (Flux): `Autoencoder2`, the method-selection experiment ("ML optimal method") |
| [`alcyon.Citation`](../Citation/index.md) | cite your code inside your code (DBLP, arXiv) |
| [`alcyon.MathData`](../MathData/index.md) | interface to math-data (local data and the server API) |
| [`alcyon.ComputationGraphs`](../ComputationGraphs/index.md) | computation graphs and their web editor (Genie, package extension) |

Old module names are kept as [deprecated aliases](deprecated.md).
