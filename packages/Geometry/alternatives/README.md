# Alternative implementation: Minkowski decomposition and chamber complex (XLVII-47)

An earlier, independent implementation of the Minkowski decomposition of polytopes and of the
chamber complex, by **XLVII-47** (git name; email mucahitucer), from the `minkDecomp` branch
of alcyon-lab (2022; commit "MinkDecomp imp. added - ChamberComplex impl. added").

| File | Contents | Needs |
|---|---|---|
| `MinkowskiDecomposition.jl` | Minkowski decomposition via the cone U(A) (`createU`, ...) | Oscar, Polyhedra, CDDLib, AbstractAlgebra, Combinatorics, Bijections |
| `MinDecompChamber.jl` | Minkowski decomposition via the chamber complex | Oscar, Polyhedra, CDDLib, AbstractAlgebra, Combinatorics |
| `ChamberComplex.jl` | chamber complex of a matrix A (`ChamberComplex(A)`, `find_Is`, `CheckR`, `powerset_f`, `last`, `issubseth`, `issubsetv`) | Polyhedra, CDDLib, AbstractAlgebra, Combinatorics |
| `test/runtests.jl` | tests of `ChamberComplex.jl` | its own environment, `test/Project.toml` (was `test/minkdecomp/` until consolidation step 5) |

These files are **not loaded by alcyon**:
- `MinkowskiDecomposition.jl` and `MinDecompChamber.jl` start with `using Oscar` (and use the old
  Oscar / AbstractAlgebra API: `PolynomialRing`, `MatrixSpace`, `right_kernel`, `P.FACETS`,
  `cube(i).pm_polytope`); Oscar is not a dependency of alcyon.
- `ChamberComplex.jl` defines `Base.issubset` methods on Polyhedra.jl types (type piracy) and a
  function `last` that shadows `Base.last`; it also uses `AbstractAlgebra.MatrixSpace` and
  `right_kernel` (removed from current AbstractAlgebra) and calls `printf`, so `ChamberComplex(A)`
  fails (recorded as `@test_broken` in the tests).

alcyon's own Minkowski decomposition and chamber complex are those of İsmail Tapan
(MinkowskiDecomposition), in `packages/Geometry/minkowski_decomposition.jl` and
`packages/Geometry/chamber_complex.jl`.

Tests (sandboxed, in their own environment, the `Project.toml` of `test/`):

    test/jl.sh --project=packages/Geometry/alternatives/test packages/Geometry/alternatives/test/runtests.jl

History: the files were `src/MinkowskiDecomp/MinkowskiDecomposition.jl`,
`src/MinkowskiDecomp/MinDecompChamber.jl` and `src/ChamberComplex/ChamberComplex.jl` (moved here
unchanged in consolidation step 3, 2026; `git log --follow` shows their history).
