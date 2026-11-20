# SLV.jl

Julia port of **SLV**, a Maple library for real algebraic numbers and exact real
solving (univariate polynomials and bivariate systems). The original author is
not recorded in the source files.

**Sources** (Maple, read-only copies):
- `SLV/{SLV,rootof,subres,INTERVALs,IntervalPow}.mpl` from https://github.com/zafeirakopoulos/milne
- the same files from https://github.com/zafeirakopoulos/PTOPO (the newer copy, 2021–2024)

The two copies differ only in `SLV.mpl`. The PTOPO copy adds `solve_h_2` (needed by
PTOPO), raises an error in `sign_at_2` for constant input, and warns in
`compute_rational_in_between`. This port is based on the PTOPO copy and so contains
both versions.

Ported on 2026-11-20. The port uses plain Julia with exact arithmetic
(`Rational{BigInt}`) and has no dependencies outside the standard library.

## Usage

```julia
using SLV
x, y = polyvar(:x), polyvar(:y)

r = solve_1((x^2 - 2) * (3x + 1))      # [-sqrt2, -1/3, sqrt2] as RootOf, sorted
sign_at_1(x - 3//2, r[3])               # -1
compare(r[3], solve_1(x^3 - 3)[1])      # -1   (sqrt2 < 3^(1/3))
s = solve_2([x^2 + y^2 - 1, x - y])     # [[alpha, beta], ...]
sign_at_2(x*y - 1//2, s[2][1], s[2][2]) # 0
```

## What was ported

| Maple | Julia |
|---|---|
| `rootof` module (poly, J, sJ, mult, other, refine, get_*, set_var, is_rational, display) | `RootOf` struct + `rootof`, `refine!`, `refine_once!`, `get_*`, `set_var!`, `is_rational`, `SLV.display` |
| `SLV:-sign_at_1`, `sign_at_2`, `compare`, `is_leq/is_equal/is_geq`, `is_in_list`, `solve_1`, `solve_2`, `solve_h_2`, `compute_rational_in_between`, `print_list_algnum_1/2`, `fdisplay_1/2` | same names |
| local `compare_rootof_rational`, `compare_by_refinement_only(_2)`, `sgn_intvl`, `copy_rootof`, ... | same names (not exported) |
| `PRS:-Var`, `PRS:-StHa`, `PRS:-display` (subres.mpl) | `SLV.PRS.Var`, `SLV.PRS.StHa`, `SLV.PRS.display` |
| `INTERVALs`/`IntervalPow` (`evalr` range arithmetic) | `Interval` with `+ - *` and exact `^`; `ieval` |

Maple kernel functionality that SLV relies on was rewritten in `src/poly.jl` and
`src/upoly.jl`: sparse multivariate polynomials (`MPoly`), `subs`, `coeff`,
`prem`, exact `divide`, resultants (Bareiss determinant of the Sylvester
matrix), determinantal subresultants, univariate gcd, square-free factorisation,
and real-root isolation (Descartes' rule of signs with bisection).

## Differences from the Maple code

- **Factorisation.** `solve_1` uses a square-free factorisation plus exact
  extraction of the rational roots, not Maple's `factors` into irreducibles.
  So a `RootOf` polynomial is square-free with no rational roots, but may be
  reducible. All the algorithms (gcd tests, interval refinement) only need it to
  be square-free. Rational roots are returned with `J = [r, r]`.
  Multiplicities are the real ones. The Maple code passes the factor index `m`
  instead of the multiplicity for linear factors, which is a bug.
- **Root isolation.** Maple's `RootFinding[Isolate]` is replaced by a
  Descartes/bisection isolator, so the isolating intervals differ.
- **`solve_2`.** Maple isolates boxes with `RootFinding[Isolate]` and then
  matches them with the factors of the resultants. The port takes the real roots
  of both resultants and keeps the pairs `(alpha, beta)` where both equations
  vanish, checked exactly with `sign_at_2` (the grid method). Results are sorted
  lexicographically with `compare`. The Maple comparator
  `compare_by_refinement_only_2` is ported but not used, because it does not
  terminate on solutions with equal x-coordinates.
- **`sign_at_2`, exact step.** The interval-arithmetic phase is kept. Maple's
  final step evaluates a `RegularChains` subresultant chain at the endpoints of
  `sJ` (a Cauchy-index count). The port replaces it with an exact zero test:
  `gcd(P_alpha(x), f(x, beta))` is computed as the first subresultant whose
  principal coefficient does not vanish at `beta`, and the test checks whether
  that gcd changes sign on alpha's isolating interval. If it does not, intervals
  are refined until interval arithmetic gives the sign. The answer is exact
  either way.
- `sign_at_1` divides by the *positive* content. Maple's `content` may carry a
  sign. Loops that Maple caps at 100 iterations run until they finish; they
  terminate because the zero case is excluded first.
- `compare_rootof_rational` returns 0 instead of raising an error when the
  rational is a root. `refine_once!` collapses the interval to a point if a
  midpoint is a root. `compare` does not require both numbers to use the same
  variable name.
- `sign_at_2` returns the sign of a constant instead of raising an error.
- The transcendental functions of `INTERVALs.mpl` (sin, exp, ...) are not ported
  (SLV does not use them). Printing goes through `Printf`.

## Tests

`test/runtests.jl` covers polynomial arithmetic, univariate isolation against
known roots (Wilkinson, Chebyshev T8, hidden non-dyadic rational roots),
`sign_at_1`, `compare`, `sign_at_2` (including exact zeros), `solve_2` on systems
with known solutions (including the Milne README system), `solve_h_2`, and
`StHa`/`Var` (Sturm-Habicht root counting). Run them with
`test/jl.sh --project=modules/SLV -e 'using Pkg; Pkg.test()'`.
