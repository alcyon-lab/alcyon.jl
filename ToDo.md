# ToDo

Known bugs, missing pieces and planned changes in alcyon. Each item says where the problem is
and what has to change. A recorded bug has a `@test_broken` (or `@test_skip`) test, which turns
into an error ("Unexpected Pass") once the bug is fixed. Change that test to `@test` at the
same time as the fix.

## Bugs recorded as broken tests

### LinearAlgebra

- **The Smith normal form fails on Rational matrices.** `smith(R)` throws for
  `R = [4//1 1//1 7//1; -1//1 -1//1 -1//1; 0//1 0//1 -3//1]`, because the elimination mixes
  `Int` literals with the element type. The same matrix as `Int` gives `[1, 3, 3]`.
  - Test: `packages/LinearAlgebra/SmithNormalForm/test/runtests.jl` (from POGASymbolic's
    `snf_errors.jl`).
  - Change: see "Remove the vendored SmithNormalForm" below. Polyhedral Omega must not depend
    on this code path.

### Geometry (the old `alcyon.Polyhedra` API: `Ray`, `Vertex`)

Tests: `packages/Geometry/test/compat.jl`.

- **`Ray{T}(::Array{T})` for a non-vector array** calls `Point(direction, n)`, a two-argument
  `Point` constructor that does not exist, so it throws `MethodError`.
  - Change: either reshape or reject matrices with a clear error, or remove the method.
- **`isforward` of the zero ray returns `nothing`**: the loop falls through.
  - Change: decide the convention (`false`, or an `ArgumentError`) and return a `Bool`.
- **`primitive` of a rational ray** such as (1/2, 1/3) does not give the primitive integer
  vector (3, 2). Only the integral entries enter the gcd.
  - Change: use `Arithmetic.primitive_integer_vector`, after checking that no caller relies
    on the old behaviour.

### Combinatorics: Polyhedral Omega

- **5 prototype cases (11, 12, 14, 18, 21) differ from the expected cones** of the removed
  Polyhedral Omega prototype. The decompositions are equivalent: the signed generating
  functions are equal, and the check is in the test. Only the cones left after elimination
  differ.
  - Test: `packages/Combinatorics/test/polyhedral_omega_prototype.jl` (cases in
    `prototype_cases.jl`).
  - Change: either make the elimination produce the prototype's cones, or accept the
    equivalence and replace the `@test_broken` with the generating-function comparison.
- **Symbolics `Num` coefficients** in `A` or `b` are not supported by `PolyhedralOmega`. The
  inputs are converted to `Symbolic.Value`.
  - Change: support `Num` input directly, or document it as unsupported in the docstring.

### AI

- **`prepare_data(mat, var)` ignores `var`.** The variable vector is appended as row 102 of
  the transposed matrix, but only rows 1:101 are read back, so it never reaches the network
  input. The input size is also hard-coded to 101×101.
  - Test: `packages/AI/test/method_selection.jl`.
  - Change: build the input from the matrix and the variable vector, with the size as a
    parameter. The trained model, if any, has to be retrained.

### Root isolation (needs Oscar)

- **h sabri's `IntervalCheckTest.jl` has 11 tests that use Oscar** (`getSqrt2`, QQBar,
  `checkOscarRoots`). They are skipped because Oscar is not installed (too heavy for the test
  machine).
  - Test: `packages/Algebra/Polynomials/RootIsolation/test/runtests.jl`.
  - Change: rewrite them on Nemo, for example `sqrt(2)` as an `alcyon.Arithmetic` algebraic
    number or a Nemo `QQBar` element, instead of Oscar.

### Citation (network)

- `dblp_query`, `dblp_bib_record` and `dblp_get_bibfile` are `@test_skip`: the suite does not
  touch the network.
  - Test: `packages/Citation/test/runtests.jl`.
  - Change: add an opt-in online test, for example with `ALCYON_ONLINE_TESTS=1`.

## Planned changes

- **Remove the vendored SmithNormalForm** (`packages/LinearAlgebra/SmithNormalForm`,
  `alcyon.LinearAlgebra.SmithNormalForm`, alias `alcyon.SmithNormalForm`). Use Nemo's `snf`
  / `snf_with_transform` instead; alcyon already depends on Nemo, which also handles the
  Rational case above after clearing denominators.
  - The only caller is `SmithNormalForm.smith(vrep)` in `packages/Geometry/cones.jl`, in
    Polyhedral Omega's fundamental parallelepiped enumeration.
  - Then delete the folder, its tests and the alias, and mention the removal in
    `doc/src/deprecated.md`.
- **Remove the deprecated alias modules and names** after a transition period. Each is
  listed in `doc/src/deprecated.md` and the README, with its tests in the packages'
  `test/compat.jl` files:
  - `alcyon.Polyhedra`, `alcyon.Symbolics`, `Geometry.PTOPO`, `Geometry.MinkowskiDecomposition`,
    `Geometry.GFPolyhedraArithmetic`, `LinearAlgebra.POGA`, `LinearAlgebra.POGASymbolic`;
  - `Polynomials.SLV`, `Polynomials.Milne`, `RootIsolationBranch`,
    `RootIsolation.PolynomialUtility`;
  - the single renamed or moved names (`createValue`, `mgcd`, `PTOPO.QQ`, `signCount`,
    `serializeVector`, ...).
- **`IterTools.product` is deprecated.** `EnumerateFundamentalParallelepiped`
  (`packages/Geometry/cones.jl`) still calls it, which gives a runtime warning in the
  suite. Change it to `Iterators.product`.

## Missing pieces (placeholders)

- **Implicit curves** (`packages/Geometry/Curves/ImplicitCurves.jl`): `implicitize(c)` is
  not implemented and raises "not implemented yet". Implicitization of parametric curves, and
  the topology of implicit curves, are still to do.
- **3D parametric curves:** PTOPO's 3D features are not in the Maple source and were not
  ported.
- **Optimization** (`packages/Optimization`): a skeleton; `linear_optimization.jl` is empty.
- **Matrix types** (`packages/LinearAlgebra/matrix.jl`): `AbstractAlcyonMatrix`,
  `AbstractAlcyonVector`, `AbstractSparseMatrix` and the matrix/vector types are
  placeholders with no fields.
- **Brion's formula for non-simple polytopes:** `tangent_cones` /
  `generating_function(P)` (`packages/Geometry/polytopes.jl`) raise an error at a vertex
  whose tangent cone is not simplicial. Triangulating the tangent cone is needed.
- **`simplify(::IndexSet)`** (`packages/Symbolic/Piecewise.jl`) returns its argument
  unchanged (`# TODO`).

## Open questions in the code (TODO comments)

- **`packages/Geometry/chamber_complex.jl`:** replacing a contained cone during the chamber
  search skipped some chambers, so it is commented out. Non-top-dimensional chambers are
  removed after the search instead. Find the cause and restore the replacement step.
- **`packages/Geometry/minkowski_decomposition.jl`:** the summand coefficients are solved
  with `\` in floating point. Solve exactly over the rationals. The commented-out call
  `SolveRationalSystem` does not exist; use Nemo, or `LinearAlgebra`'s exact helpers
  (`_exact_matrix`).
- **`packages/Symbolic/Value.jl`:** arithmetic on two `Value`s takes the union of their
  bound constants (POGA's note: "not sure about taking the union of bounds"). Decide the
  semantics.
- **`packages/Algebra/Polynomials/RootIsolation/test/polynomial_utility.jl`:** no tests yet
  for the minus remainder, `divideX` and `PLB`.

## Citations not yet in the code

Only papers with a DBLP or arXiv key can be cited with `cite(...)` today. These functions
implement published algorithms whose reference is in neither:

- **No DBLP or arXiv entry:**
  - `bareiss_det`: E. H. Bareiss, Math. Comp. 22 (1968).
  - Sturm functions (`sturm`, `getSturmSequence`, ...): C. Sturm (1835).
  - Vincent / VAS: A. J. H. Vincent (1836).
  - `complex_roots`: O. Aberth, Math. Comp. 27 (1973).
  - Brion functions (`generating_function(P)`, `tangent_cones`, `hypercube_brion`,
    `count_lattice_points`): M. Brion, Ann. Sci. ENS 21 (1988).
  - Milne functions: P. S. Milne (1992).
  - Gosper arithmetic on continued fractions: HAKMEM item 101 (1972).
  - Continued fraction of a `RootOf`: Cantor, Galyean, Zimmer, Math. Comp. 26 (1972).
  - `smith` / `snf`: H. J. S. Smith (1861).
  - The type cone, Minkowski decomposition and chamber complex (`BuildUAb`,
    `minkowski_decomposition`, `chamber_complex`, ...): I. Z. Emiris, A. Karasoulou,
    E. Tzanaki, Z. Zafeirakopoulos, "On the space of Minkowski summands of a convex polytope",
    EuroCG 2016.
  - Change: either post the EuroCG paper to arXiv and cite it by its arXiv key, or add a third
    kind of key to `alcyon.Citation` for hand-written BibTeX entries.
- **Not added yet, though they have a DBLP key:**
  - The standard references for subresultants, Sturm–Habicht (`PRS.StHa`), Aberth–Ehrlich, root
    bounds, early-termination sparse interpolation, the bivariate grid solver (`solve_2`),
    continued-fraction arithmetic and LattE.
  - Verified keys:
    - `PRS.StHa`, `computePRS`: DBLP:conf/issac/GonzalezLRR89.
    - `subresultant(s)`: DBLP:journals/jacm/Collins67, DBLP:journals/jacm/BrownT71.
    - `complex_roots`: DBLP:journals/cacm/Ehrlich67, DBLP:journals/na/Bini96.
    - Root bounds: DBLP:journals/jucs/AkritasV07.
    - `number_of_monomials_*`: DBLP:journals/jsc/KaltofenL03.
    - `generating_coefficients`: DBLP:conf/issac/KaltofenY88.
    - `solve_2`, `sign_at_2`: DBLP:journals/jsc/DiochnosET09.
    - Continued-fraction arithmetic: DBLP:journals/tc/Vuillemin90.
    - Continued fraction of a `RootOf`: DBLP:conf/ants/BrentPR96.
    - LattE I/O: DBLP:journals/jsc/LoeraHTY04.

## Not tested automatically

- **The GLMakie extension** (`ext/AlcyonGLMakieExt.jl`) is checked only by a source test,
  because GLMakie is not installed on the test machine. Run it where GLMakie is available,
  including the shared `point_style` table.
- **The Genie extension** (`ext/AlcyonGenieExt.jl`, the computation-graph editor) needs a
  manual check in a browser.
