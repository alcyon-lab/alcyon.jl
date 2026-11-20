# alcyon.jl
Alcyon - the CAS for Algebra, geometrY, Combinatorics, Optimization, and Number theory 

alcyon is a computational system for algebra, combinatorics, geometry, number theory and optimization.
It is based on JuliaLang.

## Packages

Subpackages live in `packages/` and are submodules of `alcyon` (not standalone packages):

- `alcyon.Citation`: cite your code inside your code (DBLP). See [packages/Citation/README.md](packages/Citation/README.md).
- `alcyon.MathData`: interface to math-data (local data and the math-data server API). See [packages/MathData/README.md](packages/MathData/README.md).
- `alcyon.Algebra.Polynomials.SLV`, `.Milne`: real algebraic numbers and bivariate real solving (Julia ports of the Maple SLV and Milne). See [packages/Algebra/Polynomials/SLV](packages/Algebra/Polynomials/SLV/README.md), [packages/Algebra/Polynomials/Milne](packages/Algebra/Polynomials/Milne/README.md).
- `alcyon.Algebra.Polynomials.RootIsolation`: real root isolation (Vincent, Sturm). See [packages/Algebra/Polynomials/RootIsolation](packages/Algebra/Polynomials/RootIsolation/julia/README.md). `alcyon.Algebra.Polynomials.RootIsolationBranch` is its older version from the alcyon-lab `RootIsolation` branch ([packages/Algebra/Polynomials/RootIsolationBranch](packages/Algebra/Polynomials/RootIsolationBranch)).
- `alcyon.Geometry.MinkowskiDecomposition`: Minkowski decompositions of polytopes. See [packages/Geometry/MinkowskiDecomposition/README.md](packages/Geometry/MinkowskiDecomposition/README.md). `VisualizeDecomposition` needs `using GLMakie` (package extension `AlcyonGLMakieExt`).
- `alcyon.Geometry.GFPolyhedraArithmetic`: arithmetic of generating functions of polyhedra. See [packages/Geometry/GFPolyhedraArithmetic](packages/Geometry/GFPolyhedraArithmetic/README.md).
- `alcyon.Geometry.PTOPO`: topology of parametric curves (Julia port of the Maple PTOPO). See [packages/Geometry/PTOPO/README.md](packages/Geometry/PTOPO/README.md).
- `alcyon.Symbolic` (alias `alcyon.Symbolics`): symbolic expressions: the symbolic scalar `Value`, expression utilities, piecewise structures. See [packages/Symbolic/README.md](packages/Symbolic/README.md).
- `alcyon.Geometry`: points, vertices and polyhedral cones (`PolyhedralCone`, `Ray`, `CombinationOfCones`, elimination, fundamental parallelepipeds, generating functions; [packages/Geometry/cones.jl](packages/Geometry/cones.jl)). See [packages/Geometry/README.md](packages/Geometry/README.md).
- `alcyon.LinearAlgebra.PolyhedralOmega` (function, [packages/LinearAlgebra/polyhedral_omega.jl](packages/LinearAlgebra/polyhedral_omega.jl)) and `alcyon.LinearAlgebra.POGASymbolic`: Polyhedral Omega (AbstractAlgebra and Symbolics variants). See [packages/LinearAlgebra/README.md](packages/LinearAlgebra/README.md), [packages/LinearAlgebra/POGASymbolic/README.md](packages/LinearAlgebra/POGASymbolic/README.md). `alcyon.LinearAlgebra.POGA` is a deprecated alias module. `alcyon.SmithNormalForm` (also `alcyon.LinearAlgebra.SmithNormalForm`) is a vendored copy of SmithNormalForm.jl ([packages/SmithNormalForm](packages/SmithNormalForm/README.md)).
- `alcyon.ComputationGraphs.CompGraphEditor`: web-based computation graph editor. See [packages/ComputationGraphs/CompGraphEditor/README.md](packages/ComputationGraphs/CompGraphEditor/README.md). `startEditor()` needs `using Genie` (package extension `AlcyonGenieExt`).

Module paths follow folders: `packages/<Area>/.../<X>` is the submodule `alcyon.<Area>....<X>` (e.g. `packages/Algebra/Polynomials/SLV` is `alcyon.Algebra.Polynomials.SLV`). A folder holds its module file `<X>.jl`, one file per topic (e.g. `packages/Geometry/cones.jl`), its tests in `test/`, scripts in `scripts/` and a `README.md`. Each subpackage has its tests in `packages/.../<X>/test/runtests.jl`, run by `test/jl.sh --project=. -e 'using Pkg; Pkg.test()'`.
