# Linear algebra

```@meta
CurrentModule = alcyon.LinearAlgebra
```

`alcyon.LinearAlgebra` (`src/LinearAlgebra/`) holds matrices, linear systems, their solution
by Polyhedral Omega and the vendored `SmithNormalForm`. Polyhedral Omega solves linear
Diophantine systems `LinearSystem{ZZ,NN}` (and `LinearSystem{Symbolic{ZZ},NN}`, with a symbolic
right-hand side) by computing the generating function of their non-negative integer solutions
([below](#Polyhedral-Omega)); its steps on cones (`MacmahonLifting`, the elimination) are in
[`alcyon.Geometry`](../Geometry/index.md). It was here until the concept-placement pass, in
`alcyon.Combinatorics` until 2026, and is here again (it solves linear systems).
`solve(S, f, values; output)` (integer optimization) is a method that
[`alcyon.Optimization`](../Optimization/index.md) adds. The module is loaded before
`alcyon.Geometry` (whose cones use the Smith normal form); `polyhedral_omega.jl`, which needs
the cones, is its second loading stage (`_load_polyhedral_omega()`, called by `src/alcyon.jl`
after Geometry). The old path `alcyon.LinearAlgebra.MacmahonLifting` is a deprecated binding
(see [Deprecated aliases](../user-guide/deprecated.md)).

| File / folder | Contents |
|---|---|
| `linear_system.jl` | [`LinearSystem`](@ref)`{C,S}(A, b, e)`: `A x ≥ b` (row `i` an equation when `e[i]`), coefficients in `C`, solutions in `S`; [`solve`](@ref): `solve(::LinearSystem{AbstractField,AbstractField})` is a stub, `solve(::LinearSystem{ZZ,NN})` runs Polyhedral Omega (`polyhedral_omega.jl`) |
| `polyhedral_omega.jl` | Polyhedral Omega: [`solve`](@ref)`(S::LinearSystem{ZZ,NN}; output)`, the generating function of the non-negative integer solutions (`output = :generating_function / :fraction / :string / :symbolics / :cones`), and `solve(S::LinearSystem{Symbolic{ZZ},NN}, values; output)`, with a symbolic right-hand side; the second loading stage of the module (after alcyon.Geometry). In `src/Combinatorics/` from the concept-placement pass to 2026. With an objective function it is integer optimization: [`alcyon.Optimization`](../Optimization/index.md) |
| `matrix.jl` | placeholder types [`AbstractAlcyonMatrix`](@ref), [`AbstractAlcyonVector`](@ref), [`AlcyonMatrix`](@ref), [`AlcyonVector`](@ref), [`AbstractSparseMatrix`](@ref) (formerly `AbstractMatrix`, `Matrix`, ..., which shadowed Base's) |
| `piecewise.jl` | piecewise structures, the entries of a `SymbolicMatrix`: [`Constraint`](@ref), [`CaseCondition`](@ref) (alias `Condition`), [`CaseValue`](@ref) (converts to and from `Symbolic{D}`), [`IndexSet`](@ref), [`Case`](@ref), `simplify`; constructors `createConstraint`, `createCondition`, `createIndexSet`, `createCaseValue` (alias `createValue`, deprecated); the helper `putUniqElement`. In `alcyon.Symbolic` (`src/Symbolic/piecewise.jl`) until 2026 |
| `symbolic_matrix.jl` | [`SymbolicMatrix`](@ref) (a matrix given by cases) |
| `exact_linear_algebra.jl` | internal helpers of exact linear algebra used by [`alcyon.Geometry`](../Geometry/index.md): `_exact`, `_exact_matrix` (entries as `Rational{BigInt}`), `_rank` (rank by Gaussian elimination over QQ); in `Geometry/cones.jl` until the concept-placement pass |
| `SmithNormalForm/` | [`alcyon.LinearAlgebra.SmithNormalForm`](@ref): the vendored SmithNormalForm.jl (Art; own tests and benchmark), Smith normal forms of integer matrices, used by the cones (fundamental parallelepipeds). Moved here from `packages/SmithNormalForm/` in consolidation step 5; included by `LinearAlgebra.jl` since the concept-placement pass (before, by `src/alcyon.jl` ahead of Geometry; `alcyon.SmithNormalForm` remains as a deprecated binding) |
| `test/LinearAlgebra/` | `matrices.jl`, `linear_systems.jl` (formerly the root `test/core/linearalgebra.jl`), `exact_linear_algebra.jl`, `polyhedral_omega.jl` (with `polyhedral_omega_prototype.jl` and `prototype_cases.jl`), `polyhedral_omega_symbolics.jl` (`output = :symbolics`; the former tests of the Symbolics.jl version of the Polyhedral Omega implementation), `polyhedral_omega_parametric.jl` (a symbolic right-hand side); the tests with an objective are in `test/Optimization/` |
| `scripts/LinearAlgebra/` | `polyhedral_omega_example.jl` (the example script of İsmail Tapan's Polyhedral Omega implementation), `polyhedral_omega_symbolics_example.jl` and `polyhedral_omega_birkhoff.jl` (the example scripts of its Symbolics.jl version); written for the standalone package, on alcyon's API since 2026 (`solve`; `test/jl.sh --project=. scripts/LinearAlgebra/<script>`) |

```julia
using alcyon
L, Al = alcyon.LinearAlgebra, alcyon.Algebra
# x1 + x2 = 2, x ≥ 0 as a linear Diophantine system: the generating function of its solutions,
# by Polyhedral Omega
gf = L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2], [true]))
```

## Polyhedral Omega

Polyhedral Omega [DBLP:journals/corr/BreuerZ15](@cite) computes the generating function
``\sum_{x} x_1^{x_1} \cdots x_n^{x_n}`` of the non-negative integer solutions of a linear
Diophantine system ``A x \ge b`` (equations as pairs of inequalities), the lattice points of
the polyhedron ``\{x \ge 0 : A x \ge b\}``, as a signed sum of the generating functions of
simplicial cones: MacMahon lifting → elimination of coordinates (a signed
`CombinationOfCones`) → enumeration of the fundamental parallelepipeds → the rational
generating function. The steps on cones are functions of [`alcyon.Geometry`](../Geometry/index.md)
(`MacmahonLifting`, `EliminateCoordinates`, `EnumerateFundamentalParallelepiped`,
`cone_generating_functions`); symbolic apex entries are `alcyon.Arithmetic.Symbolic{QQ}` values, evaluated
with `substitute_cone`. The implementation is İsmail Tapan's
[DBLP:journals/cca/AyyildizDTZ24](@cite).

The system is a [`LinearSystem`](@ref)`{ZZ,NN}` (integer coefficients, non-negative integer
solutions; row `i` an equation when `e[i]` is true): Polyhedral Omega solves a linear
Diophantine system, and it is the method of [`solve`](@ref) for it:

| `output` | `solve(S; output)` returns |
|---|---|
| `:generating_function` (default) | an `alcyon.Algebra.RationalGeneratingFunction` in `x1, …, xn` |
| `:fraction` | the same function as an AbstractAlgebra fraction over QQ |
| `:string` | the signed sum of the cones' terms as a string (`alcyon.Algebra.expression_string`) |
| `:symbolics` | an `alcyon.Algebra.CallableRationalFunction` in the Symbolics.jl variables `x[1:n]` |
| `:cones` | the NamedTuple `(cones, fpps)`: the `CombinationOfCones` after the elimination and, for each of its cones, the lattice points of its fundamental parallelepiped |

```julia
using alcyon
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Algebra: ZZ, NN
const L = alcyon.LinearAlgebra
# the solutions of x1 + x2 = 3, x ≥ 0 (an equation: e = [true])
S = LinearSystem{ZZ,NN}([1 1], [3], [true])
gf = L.solve(S)                         # x1^3 + x1^2*x2 + x1*x2^2 + x2^3, as a sum of cone terms
alcyon.Geometry.count_lattice_points(gf) # 4 solutions
L.solve(S; output = :fraction)          # an AbstractAlgebra fraction
p = L.solve(S; output = :symbolics)
p(2, 3)                                 # a CallableRationalFunction in Symbolics.jl variables
cones, fpps = L.solve(S; output = :cones)
# x1 + 2 x2 ≤ 4 (inequalities A x ≥ b: -x1 - 2 x2 ≥ -4)
L.solve(LinearSystem{ZZ,NN}([-1 -2], [-4]))
```

With an objective function `f`, `solve(S, f, values)` gives the generating functions that also
mark the value of `f·x`: that is integer optimization, in
[`alcyon.Optimization`](../Optimization/index.md).

### A symbolic right-hand side

A `LinearSystem{Symbolic{ZZ},NN}` has an integer matrix `A` and a right-hand side `b` whose
entries may be symbols or expressions in parameters (`Symbol`, `Expr` or
an `alcyon.Arithmetic.Symbolic` value). `solve(S, values; output)` gives, for each assignment of the
parameters in `values` (a vector of Dicts), the generating function of the solutions, in the
same `output` forms as above (`:cones` gives the guarded cones and, per assignment, the
fundamental parallelepipeds).

The elimination is done once. Each elimination step depends on the sign of an apex entry,
which is now an affine expression in the parameters (`alcyon.Arithmetic.affine_simplify` keeps it
in a canonical form), so where the sign is not known both branches are kept, each guarded by
its condition (`alcyon.Geometry.parametric_eliminate_coordinates`, which returns a
`ParametricCombinationOfCones`). For an assignment, the cones whose guards hold are exactly
those that the numeric elimination produces (`alcyon.Geometry.substitute_combination`), so the
result equals `solve` on the `LinearSystem{ZZ,NN}` with these values. The guards are not
checked for consistency, so a guarded cone may never be used. Symbols are allowed only in `b`:
the rays of the cones come from `A` and must be numeric.

```julia
using alcyon
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Arithmetic: Symbolic
using alcyon.Algebra: ZZ, NN
const L = alcyon.LinearAlgebra
# x1 + 2 x2 ≥ s, x1 + x2 ≤ u (that is, -x1 - x2 ≥ -u)
S = LinearSystem{Symbolic{ZZ},NN}([1 2; -1 -1], [:s, :(-u)])
gfs = L.solve(S, [Dict(:s => s, :u => 3) for s in 0:4])
alcyon.Geometry.count_lattice_points.(gfs)     # [10, 9, 8, 6, 4]
cones, fpps = L.solve(S, [Dict(:s => 1, :u => 3)]; output = :cones)
cones                                          # the guarded cones, e.g. "if u ≥ 0, -s + 2u ≥ 0"
```

Its history: İsmail Tapan's implementation (https://github.com/ismltpn/POGA) is the finished
version of the Polyhedral Omega prototype of Zafeirakis Zafeirakopoulos (the PO branch,
2023-05; Expr support by İsmail Tapan, 2023-10, kept in the git history; its test cases are in
`test/LinearAlgebra/prototype_cases.jl`), and its `symbolic.jl` branch is the same algorithm
with Symbolics.jl output. Both were imported under `src/LinearAlgebra/`; consolidation step 1
moved their cone code to alcyon.Geometry and made the algorithm a file of
alcyon.LinearAlgebra, step 4 made the generating function a `RationalGeneratingFunction`. The
concept-placement pass (2026) moved the algorithm to alcyon.Combinatorics (it computes the
generating function of the lattice points of a polyhedron), `MacmahonLifting` to
alcyon.Geometry, and merged the Symbolics.jl version into it (`output = :symbolics`; its
`CallableRationalFunction` is in alcyon.Algebra). In 2026 the owner made
`solve(::LinearSystem{ZZ,NN}; output)` the API (the functions on `A, b`, the alias modules of
the upstream package names and their keywords were removed, see [Removed names](@ref)), moved
the variant with an objective to alcyon.Optimization, and moved the algorithm back here: it
solves a linear Diophantine system. The
original README of the Symbolics.jl version only described how to run the standalone package
(`julia --project example.jl`; the registry `https://github.com/wildart/BoffinStuff.git` was
needed for SmithNormalForm.jl, which is vendored in alcyon.LinearAlgebra).

The five test cases of the Polyhedral Omega prototype whose cones differ from the prototype's
expected ones (cases 11, 12, 14, 18, 21, `@test_broken`) were checked in consolidation step 4:
the signed generating functions of the cones are the same rational function as those of the
expected cones (for some signs, which the cases do not record), so they are equivalent
decompositions (tested at the end of `test/LinearAlgebra/polyhedral_omega_prototype.jl`).


## Smith normal form

!!! warning "Planned removal"
    The vendored SmithNormalForm is scheduled for removal; do not build new code on it.

`alcyon.LinearAlgebra.SmithNormalForm` is a vendored copy of **SmithNormalForm.jl** by **Art**
(wildart), https://github.com/wildart/SmithNormalForm.jl, © 2017. It is a nested module (`SmithNormalForm.jl`, `bezout.jl`, `snf.jl`; tests in
`test/LinearAlgebra/SmithNormalForm/`, the upstream benchmark in `benchmarks/LinearAlgebra/SmithNormalForm/`), used by the cones of `alcyon.Geometry`
(fundamental parallelepipeds) and by Polyhedral Omega. It came with the PO branch as
`packages/SmithNormalForm/` and moved here in consolidation step 5 (2026); the upstream
`Project.toml`, `.travis.yml` and `.gitignore` were dropped (it is not a package here).

The upstream README's example, as used from alcyon:

```julia
using alcyon, LinearAlgebra
SNF = alcyon.LinearAlgebra.SmithNormalForm
M = [2 4 4; -6 6 12; 10 -4 -16]
F = SNF.smith(M)          # Smith normal form: [2 0 0; 0 6 0; 0 0 12]
F.S, F.T                  # unimodular factors
SNF.diagm(F)              # the diagonal matrix
F.S * SNF.diagm(F) * F.T == M
```

## Credits

- **Zafeirakis Zafeirakopoulos**: alcyon core (2021): `src/LinearAlgebra.jl`,
  `src/LinearAlgebra/{Matrix,LinearSystem,SymbolicMatrix}.jl`, moved here with `git mv` in
  consolidation step 2 (`LinearAlgebra.jl`, `matrix.jl`, `linear_system.jl`,
  `symbolic_matrix.jl`). **Gizem Sungu**: the `SymbolicMatrix` of the `gizem` branch, merged
  into `symbolic_matrix.jl` in step 1; the expression utilities, the index-set structures and
  their constructors, `putUniqElement` and the demo `scripts/LinearAlgebra/piecewise_demo.jl`
  (`src/Structures.jl`, `src/Init.jl`, `src/Util.jl`, `src/Test.jl` of the `gizem` branch).
- alcyon's `src/Symbolics.jl` and `src/Symbolics/Piecewise.jl` (the piecewise structures):
  first appear in Sena Erdoğan's commit `c74b82c` (2022); the original author is not certain
  from git alone (see [Credits](../developer-guide/credits.md)). Merged with the gizem
  duplicates in consolidation step 1 (alcyon.Symbolic); here since 2026.
- Consolidation step 2 (2026): the shadowing placeholder types renamed, `LinearSystem`
  constructible, `solve(::LinearSystem{ZZ,NN})` through Polyhedral Omega.
- **İsmail Tapan**: Polyhedral Omega, https://github.com/ismltpn/POGA, `master` branch up to
  2024-03-02, and its `symbolic.jl` branch, the Symbolics.jl version (`polyhedral_omega.jl`,
  the integer optimization of alcyon.Optimization, the scripts `polyhedral_omega_*.jl`, the
  tests; İsmail Tapan's po-expr run notes of 2023 are in the history). A file of this module
  from consolidation step 1 to the concept-placement pass, of alcyon.Combinatorics until 2026,
  and of this module again since.
- **Zafeirakis Zafeirakopoulos**: the Polyhedral Omega prototype (PO branch, 2023-05), whose
  test cases are `test/LinearAlgebra/prototype_cases.jl`; `solve(::LinearSystem{ZZ,NN})`
  (alcyon core); the symbolic right-hand side and the parametric elimination (2026).
- **Art** (wildart): SmithNormalForm.jl (`SmithNormalForm/`), vendored.

## API

```@docs
Main.alcyon.LinearAlgebra
Main.alcyon.LinearAlgebra.SmithNormalForm
```

```@autodocs
Modules = [Main.alcyon.LinearAlgebra, Main.alcyon.LinearAlgebra.SmithNormalForm]
Filter = t -> !(t isa Module)
```
