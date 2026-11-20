# alcyon.Combinatorics

Lattice points and generating functions of polyhedra, LattE file formats, complexes. Module
file: `Combinatorics.jl` (module `alcyon.Combinatorics`; formerly `src/Combinatorics.jl`).

| File / folder | Contents |
|---|---|
| `generating_functions.jl` | `generating_function(P::Polytope)` (Brion's theorem: the sum of the generating functions of the tangent cones), `tangent_cones`, `hypercube_generating_function`, `hypercube_brion`, `cone_sum`; simplification by black-box sparse interpolation: `count_monomials`, `laurent_polynomial`; `native_simplify_count` (Nemo's rational function field, the baseline) |
| `lattice_points.jl` | `lattice_points(P)` (enumeration), `count_lattice_points(P; method = :brion / :interpolation / :enumeration)` |
| `latte.jl` | LattE formats: `read_latte_rat`, `parse_latte_rat`, `write_latte_rat` (`.rat` generating functions, signed and rational coefficients), `load_rat_blackbox`, `read_latte_hrep`, `latte_polytope` (H-representations) |
| `complexes.jl` | `AbstractComplex`; `PolyhedralComplex` (= `alcyon.Geometry.AbstractPolyhedralComplex`) |
| `compat.jl` | `alcyon.Geometry.GFPolyhedraArithmetic`, a deprecated alias module (bound into `alcyon.Geometry` by `src/alcyon.jl`), with its submodule `MatrixBOT` |
| `test/` | `runtests.jl` runs `generating_functions.jl`, `latte.jl`, `gfpolyhedraarithmetic.jl` (the former GFPolyhedraArithmetic tests, through the alias module) |
| `benchmarks/` | GFPolyhedraArithmetic's benchmarks: `cube_benchmarks.jl` (`run_cube_benchmarks`), `run_cube_bench.jl`, `run_rational_arithmetic_bench.jl` (standalone; need BenchmarkTools / DataFrames; data in `data/GFPolyhedraArithmetic/`) |
| `scripts/SolidPartitionsOnCube/` | GFPolyhedraArithmetic's application: counting monomials of the generating function of solid partitions on a cube (standalone; `SolidPartCube.jl` includes a `CoefficientsOfPoly.jl` that is in `archive/Purgatory/`) |
| `archive/` | historical code of GFPolyhedraArithmetic, **not loaded**, see below |

The generating functions are `alcyon.Algebra.RationalGeneratingFunction`s
(`packages/Algebra/rational_functions.jl`): exact sums of terms `(Σ c x^a) / Π (1 − x^b)`,
with exact evaluation (also at poles of single terms, by Laurent expansion),
`count_lattice_points(f)` (the value at 1), and conversions to AbstractAlgebra fractions,
expressions in given variables and strings. The cones are `alcyon.Geometry.PolyhedralCone`s,
whose `generating_function` is POGA's (fundamental parallelepipeds). The sparse interpolation
(Ben-Or–Tiwari, Berlekamp–Massey, Hankel determinants and ranks) is in
`alcyon.Algebra.Polynomials` (`sparse_interpolation.jl`, `sparse_determinants.jl`).

```julia
using alcyon
const C = alcyon.Combinatorics
P = alcyon.Geometry.Polytope([[0, 0], [3, 0], [0, 3], [3, 3]])
f = C.generating_function(P)          # Brion: 4 vertex-cone terms
alcyon.Algebra.count_lattice_points(f)                # 16
C.count_lattice_points(P; method = :interpolation)    # 16, by Berlekamp–Massey
g = C.read_latte_rat("data/GFPolyhedraArithmetic/Benchmarks/instances/cubes/cube_3.ine.rat")
alcyon.Algebra.count_lattice_points(g)                # 27
C.laurent_polynomial(g)               # the 27 monomials, by sparse interpolation
```

## GFPolyhedraArithmetic

Generating Functions Of Polyhedra Arithmetic (the upstream README), by **Betsani** (git name;
the email suggests Eugenia Betsani) and **Zafeirakis Zafeirakopoulos**, 2026,
https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic (branches `main`
and `Test`; Julia files merged with history). The generating function of a polytope is a
Laurent polynomial with one monomial per lattice point, but it is given (e.g. by LattE or a
Brion/Barvinok decomposition) as an unsimplified sum of rational functions; evaluating that sum
is cheap, so it is a black box whose monomials sparse interpolation recovers.

It was loaded as `alcyon.Geometry.GFPolyhedraArithmetic` (`packages/Geometry/GFPolyhedraArithmetic/`).
Since consolidation step 4:

| Upstream | Now |
|---|---|
| `Code/Functions.jl` | `packages/Algebra/Polynomials/sparse_interpolation.jl` (unchanged functions, Nemo calls qualified; new API `ben_or_tiwari`, `sparse_interpolation`, `berlekamp_massey`) |
| `Code/MatrixBOT.jl` | `packages/Algebra/Polynomials/sparse_determinants.jl` (bugs fixed: missing AbstractAlgebra import, `nvars` used before its definition, `SymDet` converting a polynomial matrix to QQ, wrong factorization index, unnormalized null vector; new `sparse_determinant`) |
| `Benchmarks/RatParser.jl` and the signed parser of `Code/becnhmarks/methods/BoT.jl` / `BoTNemo.jl` | `latte.jl` (one parser, producing `RationalGeneratingFunction`) |
| `deprecated/Blackboxes.jl`: `hypercube`, `hypercube_brion`, `cone_sum`; `deprecated/LatteExamples.jl`: `read_latte_hrep` | `generating_functions.jl`, `latte.jl` (returning generating functions instead of closures) |
| `Benchmarks/CubeBenchmarks.jl` (`native_simplify_count`), `run_cube_bench.jl`, `run_rational_arithmetic_bench.jl` | `generating_functions.jl` and `benchmarks/` |
| `Applications/SolidPartitionsOnCube/` | `scripts/SolidPartitionsOnCube/` |
| `deprecated/` (with its script environment `Project.toml`), `Purgatory/` (with its README), `Code/G4.jl`, `Code/becnhmarks/` | `archive/` |
| `src/GFPolyhedraArithmetic.jl` | `compat.jl` (alias module) |
| `test/runtests.jl` | `test/gfpolyhedraarithmetic.jl` |

Data (LattE inputs and `.rat` files): `data/GFPolyhedraArithmetic/` (paths in the scripts
updated; the benchmark `run_rational_arithmetic_bench.jl` writes its results there,
`Benchmarks/instances/bench_results.csv`, as upstream did next to its instances).

## archive/

Historical code of GFPolyhedraArithmetic, kept for reference and credit; it is **not loaded**
by alcyon and not tested: `deprecated/` (example black boxes, a dense interpolation baseline,
comparison with `latte-count`; `Project.toml` is the environment of these scripts),
`Purgatory/` (earlier Ben-Or–Tiwari / Berlekamp–Massey experiments), `Code/G4.jl` (a 24×24
determinant for `find_det`, now through alcyon) and `Code/becnhmarks/` (`methods/BoT.jl`,
`BoTNemo.jl`: the signed `.rat` parser, modular evaluation `evaluate_mod`, minimal polynomials
modulo primes and Chinese remaindering; `Test.jl`). Authors: Betsani and Zafeirakis
Zafeirakopoulos. Data paths point to `data/GFPolyhedraArithmetic/`.

## Credits

- **Betsani** and **Zafeirakis Zafeirakopoulos**: GFPolyhedraArithmetic (see above): the LattE
  parser, black boxes, benchmarks, the sparse interpolation now in `alcyon.Algebra.Polynomials`.
- **İsmail Tapan**: the generating functions of simplicial cones (POGA, in
  `packages/Geometry/cones.jl`), used by `generating_function(P)`.
- **Zafeirakis Zafeirakopoulos** and **Sena Erdoğan**: the module skeleton
  (`src/Combinatorics.jl`, `src/Combinatorics/Complex.jl`, first in Sena Erdoğan's commit
  c74b82c, 2022).
- Consolidation step 4 (2026): `RationalGeneratingFunction`, Brion's theorem for polytopes,
  the merged parser, `lattice_points`, `count_lattice_points`, the tests.
