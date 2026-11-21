# Combinatorics

```@meta
CurrentModule = alcyon.Combinatorics
```

`alcyon.Combinatorics` (`packages/Combinatorics/`) holds lattice points and generating
functions of polyhedra, the LattE file formats and complexes.

| File / folder | Contents |
|---|---|
| `generating_functions.jl` | [`generating_function`](@ref)`(P::Polytope)` (Brion's theorem: the sum of the generating functions of the tangent cones), [`tangent_cones`](@ref), [`hypercube_generating_function`](@ref), [`hypercube_brion`](@ref), [`cone_sum`](@ref); simplification by black-box sparse interpolation: [`count_monomials`](@ref), [`laurent_polynomial`](@ref); [`native_simplify_count`](@ref) (Nemo's rational function field, the baseline) |
| `lattice_points.jl` | [`lattice_points`](@ref)`(P)` (enumeration), [`count_lattice_points`](@ref)`(P; method = :brion / :interpolation / :enumeration)` |
| `latte.jl` | LattE formats: [`read_latte_rat`](@ref), [`parse_latte_rat`](@ref), [`write_latte_rat`](@ref) (`.rat` generating functions, signed and rational coefficients), [`load_rat_blackbox`](@ref), [`read_latte_hrep`](@ref), [`latte_polytope`](@ref) (H-representations) |
| `complexes.jl` | [`AbstractComplex`](@ref); [`PolyhedralComplex`](@ref) (= `alcyon.Geometry.AbstractPolyhedralComplex`) |
| `compat.jl` | `alcyon.Geometry.GFPolyhedraArithmetic`, a deprecated alias module (bound into `alcyon.Geometry` by `src/alcyon.jl`), with its submodule `MatrixBOT`, see [Deprecated aliases](deprecated.md) |
| `test/` | `runtests.jl` runs `generating_functions.jl`, `latte.jl`, `gfpolyhedraarithmetic.jl` (the former GFPolyhedraArithmetic tests, through the alias module) |
| `benchmarks/` | GFPolyhedraArithmetic's benchmarks: `cube_benchmarks.jl` (`run_cube_benchmarks`), `run_cube_bench.jl`, `run_rational_arithmetic_bench.jl` (standalone; need BenchmarkTools / DataFrames; data in `data/GFPolyhedraArithmetic/`) |
| `scripts/SolidPartitionsOnCube/` | GFPolyhedraArithmetic's application: counting monomials of the generating function of solid partitions on a cube (standalone script; since the reorganization by concept it calls the sparse interpolation of `alcyon.Algebra.Polynomials` instead of its own stale copies, `ExponentsOfPoly.jl` and the missing `CoefficientsOfPoly.jl`) |
| `archive/` | historical code of GFPolyhedraArithmetic, **not loaded**, see below |

The generating functions are `alcyon.Algebra.RationalGeneratingFunction`s
(`packages/Algebra/rational_functions.jl`, see [Algebra](algebra.md)): exact sums of terms
`(Σ c x^a) / Π (1 − x^b)`, with exact evaluation (also at poles of single terms, by Laurent
expansion), `count_lattice_points(f)` (the value at 1), and conversions to AbstractAlgebra
fractions, expressions in given variables and strings. The cones are
`alcyon.Geometry.PolyhedralCone`s, whose `generating_function` is POGA's (fundamental
parallelepipeds). The sparse interpolation (Ben-Or–Tiwari [DBLP:conf/stoc/Ben-OrT88](@cite),
Berlekamp–Massey [DBLP:journals/tit/Massey69](@cite), Hankel determinants and ranks) is in
[`alcyon.Algebra.Polynomials`](polynomials.md) (`sparse_interpolation.jl`,
`determinants.jl`).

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
| `Code/Functions.jl` | `packages/Algebra/Polynomials/sparse_interpolation.jl` (unchanged functions, Nemo calls qualified; new API `ben_or_tiwari`, `sparse_interpolation`, and `berlekamp_massey`, since the reorganization by concept in `linear_recurrences.jl`) |
| `Code/MatrixBOT.jl` | `packages/Algebra/Polynomials/determinants.jl` (formerly `sparse_determinants.jl`; `benortiwari` is in `sparse_interpolation.jl`, MatrixBOT's copies of `number_of_monomials_rank` / `generating_monomials` are replaced by those of `sparse_interpolation.jl` since the reorganization by concept) (bugs fixed: missing AbstractAlgebra import, `nvars` used before its definition, `SymDet` converting a polynomial matrix to QQ, wrong factorization index, unnormalized null vector; new `sparse_determinant`) |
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

### archive/

Historical code of GFPolyhedraArithmetic, kept for reference and credit; it is **not loaded**
by alcyon, not part of its API and not tested. It is by **Betsani** and **Zafeirakis
Zafeirakopoulos** and was `packages/Geometry/GFPolyhedraArithmetic/{deprecated,Purgatory,Code/G4.jl,Code/becnhmarks}`
until consolidation step 4.

| Folder / file | Contents |
|---|---|
| `deprecated/` | example black boxes (`Blackboxes.jl`: hypercube, simplex, hypercube_brion, simplicial cones, cone_sum), LattE examples and comparison with `latte-count` (`LatteExamples.jl`, `LatteCompare.jl`), a dense interpolation baseline (`DenseBaseline.jl`); `Project.toml` is the environment of these scripts (kept beside them) |
| `deprecated/latte_examples/` | LattE example polytopes (H-representations) taken unmodified from the `latte-int-doc` Debian package (`/usr/share/doc/latte-int/examples/`), the example suite of [LattE integrale](https://github.com/latte-int/latte) (GPL-2, Copyright 2002-2004 J. De Loera, D. Haws, R. Hemmecke, P. Huggins, J. Tauzer, R. Yoshida): `example1`, `example2`, `cube_3.ine`, `cube_4.ine`, `24_cell`, `hickerson-10`, `garcia`, `birkhoff-4.latte`, `magic4x4` (dimensions 2 to 16, 1 to 81 lattice points: small enough for the brute-force ground truth of `LatteExamples.jl`; larger LattE stress examples such as `magic5x5`, `birkhoff-6`, `cuww1` were excluded for that reason only). LattE's native format: first line `nrows ncols`, each row `b a_1 ... a_n` meaning `b + a.x >= 0`, optional `linearity` / `nonnegative` lines; cddlib's `.ine` format wraps the same rows in `H-representation ... begin/end` (`latte-count --cdd`) |
| `Purgatory/` | earlier Ben-Or–Tiwari / Berlekamp–Massey experiments: `CoefficientsOfPoly.jl` and a README that is itself an early version of the code (prime points, Hankel matrices, `benortiwari`, `SymDet`; "in honour of panagiotiani") |
| `Code/G4.jl` | the determinant of a 24×24 polynomial matrix by `find_det` (now `alcyon.Algebra.Polynomials`) |
| `Code/becnhmarks/` | `methods/BoT.jl`, `methods/BoTNemo.jl` (signed `.rat` parser, modular evaluation `evaluate_mod`, minimal polynomials modulo primes, Chinese remaindering) and `Test.jl` |

What became library code: `Blackboxes.jl`'s `hypercube_brion`, `cone_sum` and the hypercube's
closed form are in `generating_functions.jl`; `LatteExamples.jl`'s `read_latte_hrep` and
the signed parser of `BoT.jl` are in `latte.jl`; `Code/Functions.jl` and `Code/MatrixBOT.jl`
are `packages/Algebra/Polynomials/sparse_interpolation.jl` and `determinants.jl`. Data
paths point to `data/GFPolyhedraArithmetic/` (updated in consolidation step 4; `Code/G4.jl`
loads alcyon instead of including `MatrixBOT.jl`).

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

## API

```@docs
Main.alcyon.Combinatorics
```

```@autodocs
Modules = [Main.alcyon.Combinatorics]
Filter = t -> !(t isa Module)
```
