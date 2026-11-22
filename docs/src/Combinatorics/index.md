# Combinatorics

```@meta
CurrentModule = alcyon.Combinatorics
```

`alcyon.Combinatorics` (`src/Combinatorics/`) holds generating functions of polyhedra
(Polyhedral Omega, sums of cone terms) and the LattE file formats. Brion's
generating function of a polytope, its tangent cones and its lattice points are in
[`alcyon.Geometry`](../Geometry/index.md) (`polytopes.jl`, `lattice_points.jl`) and the simplification
by black-box sparse interpolation in [`alcyon.Algebra`](../Algebra/index.md)
(`rational_function_simplification.jl`) since the concept-placement pass (2026); this module
re-exports their names (`generating_function`, `tangent_cones`, `lattice_points`,
`count_lattice_points`, `hypercube_generating_function`, `hypercube_brion`, `count_monomials`,
`laurent_polynomial`, `native_simplify_count`, `load_rat_blackbox`), so the old paths work.

| File / folder | Contents |
|---|---|
| `generating_functions.jl` | [`cone_sum`](@ref): a generating function given as a sum of simplicial cone terms (GFPolyhedraArithmetic) |
| `latte.jl` | LattE formats: [`read_latte_rat`](@ref), [`parse_latte_rat`](@ref), [`write_latte_rat`](@ref), [`latte_string`](@ref) (`.rat` generating functions, signed and rational coefficients; `latte_string` was in alcyon.Algebra until the concept-placement pass), `load_rat_blackbox(path)`, [`read_latte_hrep`](@ref), [`latte_polytope`](@ref) (H-representations) |
| `polyhedral_omega.jl` | Polyhedral Omega: the method [`solve`](@ref)`(S::LinearSystem{ZZ,NN}; output)` of `alcyon.LinearAlgebra.solve` (exported here), the generating function of the non-negative integer solutions (`output = :generating_function / :fraction / :string / :symbolics / :cones`; moved here from `src/LinearAlgebra/` in the concept-placement pass). With an objective function it is integer optimization: [`alcyon.Optimization`](../Optimization/index.md) |
| `compat.jl` | the compatibility names [`AbstractComplex`](@ref) and [`PolyhedralComplex`](@ref) (= `alcyon.Geometry.AbstractPolyhedralComplex`) of the complexes, which are in [`alcyon.Geometry`](../Geometry/index.md) (`complexes.jl`, moved there from this folder in the concept-placement pass); the deprecated alias module `alcyon.Geometry.GFPolyhedraArithmetic` (with its submodule `MatrixBOT`; bound into Geometry by `src/alcyon.jl`), see [Deprecated aliases](../user-guide/deprecated.md) |
| `test/Combinatorics/` | `runtests.jl` runs `generating_functions.jl`, `latte.jl`, `compat.jl` (the former GFPolyhedraArithmetic tests, through the alias module; `gfpolyhedraarithmetic.jl` until the concept-placement pass), `polyhedral_omega.jl` (with `polyhedral_omega_prototype.jl` and `prototype_cases.jl`), `polyhedral_omega_symbolics.jl` (`output = :symbolics`; the former tests of the Symbolics.jl version of the Polyhedral Omega implementation); the tests with an objective are in `test/Optimization/` |
| `scripts/Combinatorics/` | `polyhedral_omega_example.jl` (the example script of İsmail Tapan's Polyhedral Omega implementation), `polyhedral_omega_symbolics_example.jl` and `polyhedral_omega_birkhoff.jl` (the example scripts of its Symbolics.jl version); written for the standalone package, on alcyon's API since 2026 (`solve`; `test/jl.sh --project=. scripts/Combinatorics/<script>`) |
| `benchmarks/Combinatorics/` | GFPolyhedraArithmetic's benchmarks: `cube_benchmarks.jl` (`run_cube_benchmarks`), `run_cube_bench.jl`, `run_rational_arithmetic_bench.jl` (standalone; need BenchmarkTools / DataFrames; data in `data/GFPolyhedraArithmetic/`) |
| `scripts/Combinatorics/solid_partitions_on_cube/` | GFPolyhedraArithmetic's application: counting monomials of the generating function of solid partitions on a cube (standalone script; since the reorganization by concept it calls the sparse interpolation of `alcyon.Algebra.Polynomials` instead of its own stale copies, `ExponentsOfPoly.jl` and the missing `CoefficientsOfPoly.jl`, and evaluates its sum of rational terms as a `RationalGeneratingFunction` with `common_denominator`, instead of hand-written loops and a hard-coded denominator) |

The generating functions are `alcyon.Algebra.RationalGeneratingFunction`s
(`src/Algebra/rational_functions.jl`, see [Algebra](../Algebra/index.md)): exact sums of terms
`(Σ c x^a) / Π (1 − x^b)`, with exact evaluation (also at poles of single terms, by Laurent
expansion), `count_lattice_points(f)` (the value at 1), and conversions to AbstractAlgebra
fractions, expressions in given variables and strings. The cones are
`alcyon.Geometry.PolyhedralCone`s, whose `generating_function` is that of Polyhedral Omega
(fundamental parallelepipeds). The sparse interpolation (Ben-Or–Tiwari [DBLP:conf/stoc/Ben-OrT88](@cite),
Berlekamp–Massey [DBLP:journals/tit/Massey69](@cite), Hankel determinants and ranks) is in
[`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md) (`sparse_interpolation.jl`,
`determinants.jl`).

```julia
using alcyon
const C = alcyon.Combinatorics
g = C.read_latte_rat("data/GFPolyhedraArithmetic/Benchmarks/instances/cubes/cube_3.ine.rat")
alcyon.Geometry.count_lattice_points(g)        # 27
alcyon.Algebra.laurent_polynomial(g)           # the 27 monomials, by sparse interpolation
P = C.latte_polytope("data/GFPolyhedraArithmetic/Benchmarks/instances/cubes/cube_3.ine")
alcyon.Geometry.generating_function(P)         # Brion: the same function (8 vertex-cone terms)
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
`cone_generating_functions`); symbolic apex entries are `alcyon.Symbolic.Value`s, evaluated
with `substitute_cone`. The implementation is İsmail Tapan's
[DBLP:journals/cca/AyyildizDTZ24](@cite).

The system is an `alcyon.LinearAlgebra.LinearSystem{ZZ,NN}` (integer coefficients,
non-negative integer solutions; row `i` an equation when `e[i]` is true), and Polyhedral Omega
is its method of `solve`:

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
const C = alcyon.Combinatorics
# the solutions of x1 + x2 = 3, x ≥ 0 (an equation: e = [true])
S = LinearSystem{ZZ,NN}([1 1], [3], [true])
gf = C.solve(S)                         # x1^3 + x1^2*x2 + x1*x2^2 + x2^3, as a sum of cone terms
alcyon.Geometry.count_lattice_points(gf) # 4 solutions
C.solve(S; output = :fraction)          # an AbstractAlgebra fraction
p = C.solve(S; output = :symbolics)
p(2, 3)                                 # a CallableRationalFunction in Symbolics.jl variables
cones, fpps = C.solve(S; output = :cones)
# x1 + 2 x2 ≤ 4 (inequalities A x ≥ b: -x1 - 2 x2 ≥ -4)
C.solve(LinearSystem{ZZ,NN}([-1 -2], [-4]))
```

With an objective function `f`, `solve(S, f, values)` gives the generating functions that also
mark the value of `f·x`: that is integer optimization, in
[`alcyon.Optimization`](../Optimization/index.md).

### A symbolic right-hand side

A `LinearSystem{SymbolicZZ,NN}` has an integer matrix `A` and a right-hand side `b` whose
entries may be symbols or expressions in parameters (`Symbol`, `Expr` or
`alcyon.Symbolic.Value`). `solve(S, values; output)` gives, for each assignment of the
parameters in `values` (a vector of Dicts), the generating function of the solutions, in the
same `output` forms as above (`:cones` gives the guarded cones and, per assignment, the
fundamental parallelepipeds).

The elimination is done once. Each elimination step depends on the sign of an apex entry,
which is now an affine expression in the parameters (`alcyon.Symbolic.affine_simplify` keeps it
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
using alcyon.Algebra: SymbolicZZ, NN
const C = alcyon.Combinatorics
# x1 + 2 x2 ≥ s, x1 + x2 ≤ u (that is, -x1 - x2 ≥ -u)
S = LinearSystem{SymbolicZZ,NN}([1 2; -1 -1], [:s, :(-u)])
gfs = C.solve(S, [Dict(:s => s, :u => 3) for s in 0:4])
alcyon.Geometry.count_lattice_points.(gfs)     # [10, 9, 8, 6, 4]
cones, fpps = C.solve(S, [Dict(:s => 1, :u => 3)]; output = :cones)
cones                                          # the guarded cones, e.g. "if u ≥ 0, -s + 2u ≥ 0"
```

Its history: İsmail Tapan's implementation (https://github.com/ismltpn/POGA) is the finished
version of the Polyhedral Omega prototype of Zafeirakis Zafeirakopoulos (the PO branch,
2023-05; Expr support by İsmail Tapan, 2023-10, kept in the git history; its test cases are in
`test/Combinatorics/prototype_cases.jl`), and its `symbolic.jl` branch is the same algorithm
with Symbolics.jl output. Both were imported under `src/LinearAlgebra/`; consolidation step 1
moved their cone code to alcyon.Geometry and made the algorithm a file of
alcyon.LinearAlgebra, step 4 made the generating function a `RationalGeneratingFunction`. The
concept-placement pass (2026) moved the algorithm here (it computes the generating function of
the lattice points of a polyhedron; LinearAlgebra keeps `LinearSystem` and the generic
`solve`), `MacmahonLifting` to alcyon.Geometry, and merged the Symbolics.jl version into it
(`output = :symbolics`; its `CallableRationalFunction` is in alcyon.Algebra). In 2026 the
owner made `solve(::LinearSystem{ZZ,NN}; output)` the API (the functions on `A, b`, the
alias modules of the upstream package names and their keywords were removed, see
[Removed names](@ref)) and moved the variant with an objective to alcyon.Optimization. The
original README of the Symbolics.jl version only described how to run the standalone package
(`julia --project example.jl`; the registry `https://github.com/wildart/BoffinStuff.git` was
needed for SmithNormalForm.jl, which is vendored in alcyon.LinearAlgebra).

The five test cases of the Polyhedral Omega prototype whose cones differ from the prototype's
expected ones (cases 11, 12, 14, 18, 21, `@test_broken`) were checked in consolidation step 4:
the signed generating functions of the cones are the same rational function as those of the
expected cones (for some signs, which the cases do not record), so they are equivalent
decompositions (tested at the end of `test/Combinatorics/polyhedral_omega_prototype.jl`).

## GFPolyhedraArithmetic

Generating Functions Of Polyhedra Arithmetic, by **Betsani** (git name; the email suggests
Eugenia Betsani) and **Zafeirakis Zafeirakopoulos**, 2026,
https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic (branches `main`
and `Test`; Julia files merged with history). The generating function of a polytope is a
Laurent polynomial with one monomial per lattice point, but it is given (e.g. by LattE or a
Brion/Barvinok decomposition) as an unsimplified sum of rational functions; evaluating that sum
is cheap, so it is a black box whose monomials sparse interpolation recovers.

It was loaded as `alcyon.Geometry.GFPolyhedraArithmetic` (`packages/Geometry/GFPolyhedraArithmetic/`).
Since consolidation step 4:

| Upstream | Now |
|---|---|
| `Code/Functions.jl` | `src/Algebra/Polynomials/sparse_interpolation.jl` (unchanged functions, Nemo calls qualified; new API `ben_or_tiwari`, `sparse_interpolation`, and `berlekamp_massey`, since the reorganization by concept in `linear_recurrences.jl`) |
| `Code/MatrixBOT.jl` | `src/Algebra/Polynomials/determinants.jl` (formerly `sparse_determinants.jl`; `benortiwari` is in `sparse_interpolation.jl`, MatrixBOT's copies of `number_of_monomials_rank` / `generating_monomials` are replaced by those of `sparse_interpolation.jl` since the reorganization by concept) (bugs fixed: missing AbstractAlgebra import, `nvars` used before its definition, `SymDet` converting a polynomial matrix to QQ, wrong factorization index, unnormalized null vector; new `sparse_determinant`) |
| `Benchmarks/RatParser.jl` and the signed parser of `Code/becnhmarks/methods/BoT.jl` / `BoTNemo.jl` | `latte.jl` (one parser, producing `RationalGeneratingFunction`) |
| `deprecated/Blackboxes.jl`: `hypercube`, `hypercube_brion`, `cone_sum`; `deprecated/LatteExamples.jl`: `read_latte_hrep` | `generating_functions.jl` (`cone_sum`), `src/Geometry/lattice_points.jl` (`hypercube_generating_function`, `hypercube_brion`, since the concept-placement pass), `latte.jl` (returning generating functions instead of closures) |
| `Benchmarks/CubeBenchmarks.jl` (`native_simplify_count`), `run_cube_bench.jl`, `run_rational_arithmetic_bench.jl` | `src/Algebra/rational_function_simplification.jl` (`native_simplify_count`, since the concept-placement pass) and `benchmarks/Combinatorics/` |
| `Benchmarks/RatParser.jl`'s `parse_rat`, `parse_monomial` | the alias module (`compat.jl`; in `latte.jl` until the concept-placement pass), `parse_rat` = `read_latte_rat` |
| `Applications/SolidPartitionsOnCube/` | `scripts/Combinatorics/solid_partitions_on_cube/` |
| `deprecated/` (with its script environment `Project.toml`), `Purgatory/` (with its README), `Code/G4.jl`, `Code/becnhmarks/` | `archive/` until the clean-up of 2026, then removed (see below) |
| `src/GFPolyhedraArithmetic.jl` | `compat.jl` (alias module) |
| `test/runtests.jl` | `test/Combinatorics/compat.jl` |

Data (LattE inputs and `.rat` files): `data/GFPolyhedraArithmetic/` (paths in the scripts
updated; the benchmark `run_rational_arithmetic_bench.jl` writes its results there,
`Benchmarks/instances/bench_results.csv`, as upstream did next to its instances).

### Historical code (removed `archive/`)

Historical code of GFPolyhedraArithmetic, by **Betsani** and **Zafeirakis Zafeirakopoulos**,
was kept in `packages/Combinatorics/archive/` (from consolidation step 4; before that
`packages/Geometry/GFPolyhedraArithmetic/{deprecated,Purgatory,Code/G4.jl,Code/becnhmarks}`). It
was never loaded by alcyon, not part of its API and not tested, so the clean-up of 2026 removed
it; the files remain in the history of the repository (e.g. at tag `merged-layout`). Its
script environment, `deprecated/Project.toml`, was also the environment of the benchmarks in
`benchmarks/Combinatorics/`; their packages (BenchmarkTools, DataFrames, Primes) are now dependencies of
alcyon, and the benchmarks run with `test/jl.sh --project=. benchmarks/Combinatorics/<file>`.
The LattE example polytopes are data, in `data/GFPolyhedraArithmetic/deprecated/latte_examples/`.

| Folder / file | Contents |
|---|---|
| `deprecated/` | example black boxes (`Blackboxes.jl`: hypercube, simplex, hypercube_brion, simplicial cones, cone_sum), LattE examples and comparison with `latte-count` (`LatteExamples.jl`, `LatteCompare.jl`), a dense interpolation baseline (`DenseBaseline.jl`); `Project.toml` was the environment of these scripts |
| `deprecated/latte_examples/` (in `data/GFPolyhedraArithmetic/`) | LattE example polytopes (H-representations) taken unmodified from the `latte-int-doc` Debian package (`/usr/share/doc/latte-int/examples/`), the example suite of [LattE integrale](https://github.com/latte-int/latte) (Copyright 2002-2004 J. De Loera, D. Haws, R. Hemmecke, P. Huggins, J. Tauzer, R. Yoshida): `example1`, `example2`, `cube_3.ine`, `cube_4.ine`, `24_cell`, `hickerson-10`, `garcia`, `birkhoff-4.latte`, `magic4x4` (dimensions 2 to 16, 1 to 81 lattice points: small enough for the brute-force ground truth of `LatteExamples.jl`; larger LattE stress examples such as `magic5x5`, `birkhoff-6`, `cuww1` were excluded for that reason only). LattE's native format: first line `nrows ncols`, each row `b a_1 ... a_n` meaning `b + a.x >= 0`, optional `linearity` / `nonnegative` lines; cddlib's `.ine` format wraps the same rows in `H-representation ... begin/end` (`latte-count --cdd`) |
| `Purgatory/` | earlier Ben-Or–Tiwari / Berlekamp–Massey experiments: `CoefficientsOfPoly.jl` and a README that is itself an early version of the code (prime points, Hankel matrices, `benortiwari`, `SymDet`; "in honour of panagiotiani") |
| `Code/G4.jl` | the determinant of a 24×24 polynomial matrix by `find_det` (now `alcyon.Algebra.Polynomials`) |
| `Code/becnhmarks/` | `methods/BoT.jl`, `methods/BoTNemo.jl` (signed `.rat` parser, modular evaluation `evaluate_mod`, minimal polynomials modulo primes, Chinese remaindering) and `Test.jl` |

What became library code: `Blackboxes.jl`'s `cone_sum` is in `generating_functions.jl`,
`hypercube_brion` and the hypercube's closed form in `src/Geometry/lattice_points.jl`; `LatteExamples.jl`'s `read_latte_hrep` and
the signed parser of `BoT.jl` are in `latte.jl`; `Code/Functions.jl` and `Code/MatrixBOT.jl`
are `src/Algebra/Polynomials/sparse_interpolation.jl` and `determinants.jl`. Data
paths point to `data/GFPolyhedraArithmetic/` (updated in consolidation step 4; `Code/G4.jl`
loads alcyon instead of including `MatrixBOT.jl`).

## Credits

- **Betsani** and **Zafeirakis Zafeirakopoulos**: GFPolyhedraArithmetic (see above): the LattE
  parser, black boxes, benchmarks, the sparse interpolation now in `alcyon.Algebra.Polynomials`.
- **İsmail Tapan**: the generating functions of simplicial cones (from his Polyhedral Omega
  implementation, in `src/Geometry/cones.jl`), used by `generating_function(P)`; Polyhedral
  Omega: https://github.com/ismltpn/POGA, `master` branch up to 2024-03-02, and its
  `symbolic.jl` branch, the Symbolics.jl version (`polyhedral_omega.jl`, the integer
  optimization of alcyon.Optimization, the scripts `polyhedral_omega_*.jl`, the tests; İsmail
  Tapan's po-expr run notes of 2023 are in the history).
- **Zafeirakis Zafeirakopoulos**: the Polyhedral Omega prototype (PO branch, 2023-05), whose
  test cases are `test/Combinatorics/prototype_cases.jl`; `solve(::LinearSystem{ZZ,NN})` (alcyon core).
- **Zafeirakis Zafeirakopoulos** and **Sena Erdoğan**: the module skeleton
  (`src/Combinatorics.jl`, `src/Combinatorics/Complex.jl`, first in Sena Erdoğan's commit
  c74b82c, 2022).
- Consolidation step 4 (2026): `RationalGeneratingFunction`, Brion's theorem for polytopes,
  the merged parser, `lattice_points`, `count_lattice_points`, the tests (Brion and the lattice
  points in alcyon.Geometry since the concept-placement pass).

## API

```@docs
Main.alcyon.Combinatorics
```

```@autodocs
Modules = [Main.alcyon.Combinatorics]
Filter = t -> !(t isa Module)
```
