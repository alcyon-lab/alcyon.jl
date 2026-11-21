# Root isolation

```@meta
CurrentModule = alcyon.Algebra.Polynomials.RootIsolation
```

`alcyon.Algebra.Polynomials.RootIsolation` (`src/Algebra/Polynomials/RootIsolation/`) is
real root isolation of univariate polynomials and real solving of bivariate systems, all on the
polynomial types of [`alcyon.Algebra.Polynomials`](../index.md). It is loaded after
[`alcyon.Arithmetic`](../../../Arithmetic/index.md), whose real algebraic numbers `RootOf` the solvers return.

| File / folder | Contents |
|---|---|
| `descartes.jl` | Descartes' rule of signs with bisection: [`descartes`](@ref), [`isolate_real_roots`](@ref), [`descartes_count`](@ref) ([`root_bound`](@ref), the initial interval, is in `alcyon.Algebra.Polynomials`, `root_bounds.jl`, and re-exported here) — SLV port |
| `sturm.jl` | Sturm sequences: [`sturm`](@ref), [`sturm_sequence`](@ref), [`count_real_roots`](@ref); module [`SturmModule`](@ref) (`getSturmSequence`, `signCount`, `Sturm`) — h sabri |
| `vincent.jl` | continued fractions (VAS): [`vincent`](@ref); module [`VincentModule`](@ref) (`Vincent`, `findIntervals`, `sortIntervals`) — h sabri |
| `real_solving.jl` | real solving into real algebraic numbers (`RootOf`): [`solve_1`](@ref) (the real roots of a univariate polynomial), [`solve_2`](@ref), [`solve_h_2`](@ref) (bivariate systems by resultant projection) — SLV port (formerly `bivariate.jl`, with `solve_1` in `descartes.jl`) |
| `milne.jl` | [`solveMilne`](@ref) and its steps (Milne's volume function) — Milne port (its sign-permanence count `per` is `PRS.per` of `alcyon.Algebra.Polynomials`, re-exported here) |
| `benchmarks/Algebra/Polynomials/RootIsolation/` | h sabri's benchmarks against Oscar / MPSolve (`Performance.jl`, `correctness/`, `reports/`); `branch/` the versions of the alcyon-lab RootIsolation branch. Not loaded; they need Oscar, BenchmarkTools, ... |
| `data/rootisolation/generators/` | h sabri's dataset generators (`DataSetGenerator.jl`, `RootGenerator.jl`, `PolynomialWithRoots.jl`, `FloatGenerator.jl`, the reader `DataSet.jl`), next to the data they produce, `data/rootisolation/`; the branch versions are in `data/alcyon-lab-RootIsolation/generators/`, next to `data/alcyon-lab-RootIsolation/results/` (`data_generators/` and `data_generators/branch/` of the module folder until the layout restructure of 2026) |
| `scripts/Algebra/Polynomials/RootIsolation/` | `graph/` (plots of the benchmark results, data in `data/rootisolation/graph/data`), `mpsolve/` (MPSolve runs) |

h sabri's module [`PolynomialUtility`](../../../user-guide/deprecated.md) (synthetic division, transformations, root bounds
of Kioustelidis / Cauchy, the number helpers, ...; on alcyon's and on Polynomials.jl
polynomials) was the file `polynomial_utility.jl` of this folder. Since the reorganization by
concept every one of its functions is h sabri's name for an operation of
`alcyon.Algebra.Polynomials` (`taylor_shift`, `reversal`, `reflection`, `squarefree_part`,
`sign_variations`, the root bounds of `root_bounds.jl`) or `alcyon.Arithmetic` (number
helpers), so it is a compatibility module defined with the deprecated aliases (`compat.jl`,
`RootIsolationBranch.PolynomialUtility`), still reachable as
`alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility`; `SturmModule` and
`VincentModule` call the operations directly. Its `signCount` and `serializeVector` were
`alcyon.Arithmetic.signCount` / `serializeVector` from consolidation step 2 on (now deprecated
aliases there).
| `test/Algebra/Polynomials/RootIsolation/` | `runtests.jl` (h sabri's tests and scripts `upstream/`, `polynomial_utility.jl`), `slv.jl`, `milne.jl`, `agreement.jl` |

## One format for isolating intervals

`descartes(p)`, `sturm(p)`, `vincent(p)` and `real_root_intervals(p; method = :descartes |
:sturm | :vincent)` return the distinct real roots of `p` as a sorted vector of pairwise disjoint
intervals `(a, b)` of `Rational{BigInt}`: `(r, r)` is the exact rational root `r`, `a < b` the
open interval containing one irrational (or not detected rational) root. The tests check that
the three methods agree. `SturmModule.Sturm` and `VincentModule.Vincent` keep h sabri's output
(`[a, b]` vectors, `±1//0` for infinite endpoints).

```julia
using alcyon, alcyon.Algebra.Polynomials, alcyon.Algebra.Polynomials.RootIsolation
x, y = polyvar(:x), polyvar(:y)
descartes((x^2 - 2) * (3x + 1))   # [(-23//16, -11//8), (-1//3, -1//3), (11//8, 23//16)]
vincent((x^2 - 2) * (3x + 1))     # the same roots, other intervals
r = solve_1((x^2 - 2) * (3x + 1)) # [RootOf(...), ...] (alcyon.Arithmetic)
s = solve_2([x^2 + y^2 - 1, x - y])
boxes, times = solveMilne(2x^2 + 3x*y + y^2 - 3, 4x^2 + 7y^2 + 9y, 1)
```

The methods: Descartes' rule of signs with bisection is the algorithm of Collins and Akritas
[DBLP:conf/issac/CollinsA76](@cite); the continued fractions method is that of Vincent,
Akritas and Strzeboński [DBLP:conf/casc/AkritasSV07](@cite); Milne's volume function is the
subject of [DBLP:journals/jsc/BriandR09](@cite).

Former module paths: `alcyon.Algebra.Polynomials.SLV`, `.Milne` and `.RootIsolationBranch`
are deprecated alias modules (`src/Algebra/Polynomials/compat.jl`, see
[Deprecated aliases](../../../user-guide/deprecated.md)).

## Bugs fixed in consolidation step 2

- `Sturm` on a polynomial with a repeated root recursed forever (StackOverflowError); it now
  uses the square-free part. A root at 0 that is the only root in `(-∞, 0]` is now `[0, 0]`.
- `Vincent` lost a root at 0 (only `x = 1` was tested).
- `PolynomialUtility`'s `divide`, `gcd`, `squareFreeFactorization`, `isSquareFree` and
  `minusPolynomial` of the zero polynomial no longer worked with the current Polynomials.jl;
  they are alcyon's operations now.

## Credits

- **h sabri** (git name; hsabri75): RootIsolation, https://github.com/hsabri75/rootisolation
  (Julia code merged with its history) and the `RootIsolation` branch of
  https://gitlab.com/alcyon-lab/alcyon.jl (2021–2023): Sturm, Vincent, PolynomialUtility,
  benchmarks, dataset generators, graphs, MPSolve scripts. The two versions of `Sturm.jl`,
  `Vincent.jl` and `PolynomialUtility.jl` were byte-identical and are collapsed into one copy;
  the differing benchmark and dataset files are both kept. Formerly
  `packages/Algebra/Polynomials/RootIsolation/julia/` and `.../RootIsolationBranch/`.
- **SLV port** (Julia port, 2026, of the Maple library SLV, original author not recorded):
  Descartes isolation, `solve_1`, `solve_2`, `solve_h_2` (formerly
  `packages/Algebra/Polynomials/SLV/src/{upoly,SLV}.jl`).
- **Zafeirakis Zafeirakopoulos**: Milne (Maple), https://github.com/zafeirakopoulos/milne;
  Julia port 2026 (formerly `packages/Algebra/Polynomials/Milne/src/Milne.jl`).
- Consolidation step 2 (2026): one module on alcyon's polynomial types, the common interval
  format, `real_root_intervals`, the fixes above.

## Milne (notes of the port's README)

Milne isolates the real solutions of bivariate polynomial systems using Milne's volume
function; each box `[a, b, c, d]` contains exactly one real solution in `[a,b] × [c,d]`
(`alcyon.Arithmetic.Box2D(box)` converts one). `times` holds the timings for the volume
function, initial box, PRS, subdivision, and total, as in the Maple output.
`solveMilne(h1, h2, 1)` reproduces the README of the Maple package
(`[[-2, -3//4, -5//4, 1//2], [-3//4, 1//2, -5//4, 1//2]]`); `bound = :cauchy` gives its older
output `[[-5/4,-3/8,-5/4,-3/8], [-3/8,1/2,-5/4,-3/8]]`. The Sylvester-Habicht sequence comes from
`alcyon.Algebra.Polynomials.PRS`.

### What was ported

`solveMilne`, `computeVF`, `computeInitialBox`, `computePRS` (selector 1),
`subdiv2`, `per` (since the reorganization by concept `PRS.per` of
`alcyon.Algebra.Polynomials`, next to `PRS.Var`; re-exported here), and the local
`MaxBoundRoots` (its `bound = :cauchy` is `cauchy_bound` of `alcyon.Algebra.Polynomials`). The variables `u, t, s` that
Maple uses implicitly are generated internally, and renamed if they clash with
the input variables.

### Not ported / differences

- `computeVF_multires` is not ported. It uses Maple's `mbezout`. Calling it
  raises an error.
- `computePRS` selectors 2 and 3 are not ported. They call `PRS:-subresPRS` and
  `PRS:-primpartPRS`, which do not exist in the Maple `PRS` module, so they
  never worked. Calling them raises an error. The local `primpartPRS` was not
  ported either.
- `MaxBoundRoots` uses `[coeffs(p)][1]` in Maple, whose order is unspecified.
  The leading coefficient is the choice that reproduces the README exactly.
  With that choice the result is **not a root bound** in general. For example,
  for the system `x^2 + 2y^2 = 6, xy = 1` the initial box holds only 2 of the 4
  real solutions. The option `bound = :cauchy` uses the Cauchy bound and finds
  all of them. The default stays `:maple` to keep the port faithful.
- Like the original, the method assumes generic position. For example, for the
  symmetric system `x^2 + y^2 = 4, xy = 1` the last Sylvester-Habicht element
  vanishes on `t = s`, which is the diagonal through the corners of the initial
  box. The port then warns "FAIL! Last element was 0..." and returns `[]`, as
  the Maple code does.
- `subdiv2` has a `max_loops` safety limit (default 10^6). The Maple version
  has this limit commented out.
- The output is `(boxes, times)` instead of one flat Maple list.

## API

```@docs
Main.alcyon.Algebra.Polynomials.RootIsolation
Main.alcyon.Algebra.Polynomials.RootIsolation.SturmModule
Main.alcyon.Algebra.Polynomials.RootIsolation.VincentModule
```

```@autodocs
Modules = [Main.alcyon.Algebra.Polynomials.RootIsolation, Main.alcyon.Algebra.Polynomials.RootIsolation.SturmModule,
           Main.alcyon.Algebra.Polynomials.RootIsolation.VincentModule]
Filter = t -> !(t isa Module)
```
