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
  - Test: `test/LinearAlgebra/SmithNormalForm/runtests.jl` (from `snf_errors.jl` of the
    Symbolics.jl version of İsmail Tapan's Polyhedral Omega implementation).
  - Change: see "Remove the vendored SmithNormalForm" below. Polyhedral Omega must not depend
    on this code path.

### Geometry (the old `alcyon.Polyhedra` API: `Ray`, `Vertex`)

Tests: `test/Geometry/compat.jl`.

- **`isforward` of the zero ray returns `nothing`**: the loop falls through.
  - Change: decide the convention (`false`, or an `ArgumentError`) and return a `Bool`.
- **`primitive` of a rational ray** such as (1/2, 1/3) does not give the primitive integer
  vector (3, 2). Only the integral entries enter the gcd.
  - Change: use `Arithmetic.primitive_integer_vector`, after checking that no caller relies
    on the old behaviour.

### LinearAlgebra: Polyhedral Omega

- **5 prototype cases (11, 12, 14, 18, 21) differ from the expected cones** of the removed
  Polyhedral Omega prototype. The decompositions are equivalent: the signed generating
  functions are equal, and the check is in the test. Only the cones left after elimination
  differ.
  - Test: `test/LinearAlgebra/polyhedral_omega_prototype.jl` (cases in
    `prototype_cases.jl`).
  - Change: either make the elimination produce the prototype's cones, or accept the
    equivalence and replace the `@test_broken` with the generating-function comparison.
- **Symbolic coefficients are supported only in `b`.** `solve(::LinearSystem{Symbolic{ZZ},NN},
  values)` (2026) takes symbols in the right-hand side, evaluated per assignment. Not supported:
  - symbols in `A`: the rays of the cones must be numeric for the elimination;
  - Symbolics.jl `Num` entries: they are rejected, so write the parameters as `Symbol`s or
    `Expr`s;
  - a parametric generating function: the result is given only for assigned values.
    `output = :cones` gives the guarded cones, but the fundamental parallelepipeds depend
    on the values.
  - Change: a parametric generating function, for example one per chamber of the guards,
    would need a symbolic enumeration of the fundamental parallelepipeds.
- **The guards are checked for consistency over the rationals only**
  (`consistent_guards`, `src/Geometry/cones.jl`, by Fourier–Motzkin). The parameters of a
  `Symbolic{ZZ}` system are usually integers, so a guard set such as `-1 < t < 0` is kept
  although no integer satisfies it. Such cones are never used, but they enlarge the result.
  Fourier–Motzkin is also doubly exponential in the worst case; above 5000 rows the check
  answers "consistent" (undecided).
  - Change: if the parameters are declared integer, tighten the strict guards
    (`a·p < c` with integer `a` is `a·p ≤ ⌈c⌉ − 1`) or use an integer feasibility test; merge
    the cones that are equal under complementary guards.
- **Only `LinearSystem{Symbolic{ZZ},NN}` has a solver.** The symbolic values
  `alcyon.Arithmetic.Symbolic{D}` have arithmetic in every domain, but the domain is only a
  tag and is not checked: for example `Symbolic{ZZ}(:t) // 2` is still a `Symbolic{ZZ}`.
  - Change: decide the semantics, either promote (`//` on `Symbolic{ZZ}` gives `Symbolic{QQ}`)
    or check membership; then add solvers for the other domains.

### AI

- **`prepare_data(mat, var)` ignores `var`.** The variable vector is appended as row 102 of
  the transposed matrix, but only rows 1:101 are read back, so it never reaches the network
  input. The input size is also hard-coded to 101×101.
  - Test: `test/AI/method_selection.jl`.
  - Change: build the input from the matrix and the variable vector, with the size as a
    parameter. The trained model, if any, has to be retrained.

### Root isolation (needs Oscar)

- **h sabri's `IntervalCheckTest.jl` has 11 tests that use Oscar** (`getSqrt2`, QQBar,
  `checkOscarRoots`). They are skipped because Oscar is not installed (too heavy for the test
  machine).
  - Test: `test/Algebra/Polynomials/RootIsolation/runtests.jl`.
  - Change: rewrite them on Nemo, for example `sqrt(2)` as an `alcyon.Arithmetic` algebraic
    number or a Nemo `QQBar` element, instead of Oscar.

### Citation (network)

- `dblp_query`, `dblp_bib_record` and `dblp_get_bibfile` are `@test_skip`: the suite does not
  touch the network.
  - Test: `test/Citation/runtests.jl`.
  - Change: add an opt-in online test, for example with `ALCYON_ONLINE_TESTS=1`.

## Planned changes

- **Remove the vendored SmithNormalForm** (`src/LinearAlgebra/SmithNormalForm`,
  `alcyon.LinearAlgebra.SmithNormalForm`, alias `alcyon.SmithNormalForm`). Use Nemo's `snf`
  / `snf_with_transform` instead; alcyon already depends on Nemo, which also handles the
  Rational case above after clearing denominators.
  - The only caller is `SmithNormalForm.smith(vrep)` in `src/Geometry/cones.jl`, in
    Polyhedral Omega's fundamental parallelepiped enumeration.
  - Then delete the folder, its tests and the alias, and mention the removal in
    `docs/src/user-guide/deprecated.md`.
- **A Lean proof for every computation** (`alcyon.Certification`, the Lean project `lean/`;
  docs/src/Certification/index.md). Done: `LinearAlgebra._rank`. Next:
  - the compiled checker (`alcyon-check`, `verify(…; method = :compiled)`) is done for the rank;
    at 200×200 it takes about 1 min and the Julia witness (`_rank_witness`, Gauss–Jordan over
    `Rational{BigInt}`) about 2.5 min: a fraction-free (integer) witness would make both faster;
  - LinearAlgebra: Gaussian elimination `solve(::LinearSystem{AbstractField,AbstractField})` is
    a stub (`return true`); with a solution (`IsSolution`, lean/Alcyon/Spec/LinearAlgebra.lean)
    or a Farkas certificate of infeasibility;
  - the other modules, cheapest first: gcds and simplified rational functions (Bézout
    coefficients, `ring`), Smith normal form via Nemo (`U*A*V = D`, unimodular U, V),
    continued fractions, Fourier–Motzkin (nonnegative multipliers), isolating intervals of
    real algebraic numbers (a sign change; completeness needs Sturm's theorem in Lean);
    generating functions of polyhedra (Brion, Polyhedral Omega) need Brion's theorem in Lean;
  - a test that every exported function of a mathematical module either has a method of
    `Certification.certificate` or is listed as uncertified, with the reason.
- **Remove the deprecated alias modules and names** after a transition period. Each is
  listed in `docs/src/user-guide/deprecated.md` and the README, with its tests in the modules'
  `test/<M>/compat.jl` files:
  - `alcyon.Polyhedra`, `Geometry.PTOPO`, `Geometry.MinkowskiDecomposition`,
    `Geometry.GFPolyhedraArithmetic`;
  - `Polynomials.SLV`, `Polynomials.Milne`, `RootIsolationBranch`,
    `RootIsolation.PolynomialUtility`;
  - the single renamed or moved names (`createValue`, `mgcd`, `PTOPO.QQ`, `signCount`,
    `serializeVector`, ...).

## Missing pieces (placeholders)

- **The family `Polynomial{C,E,V}` and symbolic polynomials** (2026, `src/Algebra/Polynomials/`):
  not done yet:
  - mixing coefficient domains (a `ZZ` and a `QQ` polynomial in one `RationalFunction`, a
    `SparsePolynomial` with a Nemo-backed one) needs promotion rules;
  - `degree` and division with remainder for `SparsePolynomial` (symbolic exponents have no
    order);
  - `RationalGeneratingFunction` (`src/Algebra/rational_functions.jl`) is not a member of
    `RationalFunction{C,ZZ,Multivariate}`; decide whether it should be;
  - quotients with a symbolic number of terms, e.g. `(x^n - y^n)/(x - y) = Σ_{k=0}^{n-1} x^k
    y^(n-1-k)`, need a representation of symbolic sums (outside Watt's ring);
  - symbolic parameters in the coefficients (other than integer powers `b^e`) are not lifted;
    `factor` / `simplify` leave such rational functions alone;
  - Watt's projection (evaluation and interpolation) algorithms are not implemented (Malenfant
    found the extension method faster);
  - the `:sparse` gcd keeps the largest regroupable product of the factors of the image gcd;
    that it is the maximal uniform gcd is Watt's claim, not checked here;
  - the decomposition works over QQ: decompositions that need roots of unity in the
    coefficients (Watt's Condition 2, over C) are not found;
  - Gröbner bases of symbolic polynomials (term orders that specialize) are open (Watt 2017).

- **Implicit curves** (`src/Geometry/Curves/implicit_curves.jl`): `implicitize(c)` is
  not implemented and raises "not implemented yet". Implicitization of parametric curves, and
  the topology of implicit curves, are still to do.
- **3D parametric curves:** PTOPO's 3D features are not in the Maple source and were not
  ported.
- **Optimization** (`src/Optimization`): only integer optimization by Polyhedral Omega
  (`integer_optimization.jl`, `solve(S, f, values)`, which returns generating functions; reading
  the optimum and the optimal solutions off them is left to the caller). Linear optimization is
  not written (its empty placeholder `linear_optimization.jl` was removed in 2026).
- **Matrix types** (`src/LinearAlgebra/matrix.jl`): `AbstractAlcyonMatrix`,
  `AbstractAlcyonVector`, `AbstractSparseMatrix` and the matrix/vector types are
  placeholders with no fields.
- **Brion's formula for non-simple polytopes:** `tangent_cones` /
  `generating_function(P)` (`src/Geometry/polytopes.jl`) raise an error at a vertex
  whose tangent cone is not simplicial. Triangulating the tangent cone is needed.
- **`simplify(::IndexSet)`** (`src/Functions/piecewise.jl`) returns its argument
  unchanged (`# TODO`).

## Open questions in the code (TODO comments)

- **`src/Geometry/chamber_complex.jl`:** replacing a contained cone during the chamber
  search skipped some chambers, so it is commented out. Non-top-dimensional chambers are
  removed after the search instead. Find the cause and restore the replacement step.
- **`src/Geometry/minkowski_decomposition.jl`:** the summand coefficients are solved
  with `\` in floating point. Solve exactly over the rationals. The commented-out call
  `SolveRationalSystem` does not exist; use Nemo, or `LinearAlgebra`'s exact helpers
  (`_exact_matrix`).
- **`src/Arithmetic/symbolic.jl`:** arithmetic on two `Symbolic` values takes the union of their
  bound constants (the upstream note: "not sure about taking the union of bounds"). Decide the
  semantics.
- **`test/Algebra/Polynomials/RootIsolation/polynomial_utility.jl`:** no tests yet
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
  - Integer-valued polynomials (`binomial_basis`, `is_integer_valued`, `fixed_divisor`,
    `src/Arithmetic/integer_valued.jl`): A. Ostrowski and G. Pólya, J. Reine Angew. Math. 149
    (1919); cited through Watt, `DBLP:conf/dagstuhl/Watt06a`.
  - The sparse-exponent method of `factorization` / `gcd` (`method = :sparse`,
    `src/Algebra/Polynomials/symbolic_factorization.jl`): S. M. Watt, "Symbolic Polynomials with
    Sparse Exponents", Milestones in Computer Algebra (2008), not in DBLP; the code cites
    `DBLP:conf/dagstuhl/Watt06a`.
  - M. Malenfant, "A Comparison of Two Families of Algorithms for Symbolic Polynomials", MSc
    thesis, Western Ontario (2007): mentioned in the docstrings, not in DBLP.
  - The type cone, Minkowski decomposition and chamber complex (`BuildUAb`,
    `minkowski_decomposition`, `chamber_complex`, ...): I. Z. Emiris, A. Karasoulou,
    E. Tzanaki, Z. Zafeirakopoulos, "On the space of Minkowski summands of a convex polytope",
    EuroCG 2016.
  - Change: either post the EuroCG paper to arXiv and cite it by its arXiv key, or add a third
    kind of key to `alcyon.Citation` for hand-written BibTeX entries.
- **Not added yet, though they have a DBLP key:**
  - The standard references for subresultants, Sturm–Habicht (`PRS.StHa`), Aberth–Ehrlich, root
    bounds, continued-fraction arithmetic and LattE.
  - Verified keys:
    - `PRS.StHa`, `computePRS`: DBLP:conf/issac/GonzalezLRR89.
    - `subresultant(s)`: DBLP:journals/jacm/Collins67, DBLP:journals/jacm/BrownT71.
    - `complex_roots`: DBLP:journals/cacm/Ehrlich67, DBLP:journals/na/Bini96.
    - Root bounds: DBLP:journals/jucs/AkritasV07.
    - Continued-fraction arithmetic: DBLP:journals/tc/Vuillemin90.
    - Continued fraction of a `RootOf`: DBLP:conf/ants/BrentPR96.
    - LattE I/O: DBLP:journals/jsc/LoeraHTY04.

## Not tested automatically

- **The GLMakie extension** (`ext/AlcyonGLMakieExt.jl`) is checked only by a source test,
  because GLMakie is not installed on the test machine. Run it where GLMakie is available,
  including the shared `point_style` table.
- **The Genie extension** (`ext/AlcyonGenieExt.jl`, the computation-graph editor) needs a
  manual check in a browser.
