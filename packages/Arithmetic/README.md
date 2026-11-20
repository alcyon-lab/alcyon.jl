# alcyon.Arithmetic

Exact real arithmetic. Module file: `Arithmetic.jl`. It uses the polynomials of
`alcyon.Algebra.Polynomials`; the root-isolation algorithms of
`alcyon.Algebra.Polynomials.RootIsolation` return its algebraic numbers.

| File | Contents |
|---|---|
| `real_algebraic_numbers.jl` | `RootOf`: a real algebraic number as a square-free integer polynomial and an isolating interval; `rootof`, `refine!`, `get_*`, `compare` (also `<`, `isless`, `sort`), `is_equal`, `sign_at_1` (sign of a univariate polynomial at an algebraic number), `sign_at_2` (of a bivariate polynomial at a point of algebraic numbers), `compute_rational_in_between`, printing |
| `continued_fractions.jl` | `ContinuedFraction` (lazy; from integers, rationals, term lists, the positive root of a polynomial, a generator function, a `RootOf`) with Gosper's arithmetic `+ - * /`, `to_rational`, `compute_next_convergent`, iteration; `continued_fraction(x::Rational)`, `continued_fraction(alpha::RootOf, n)`; `convergents`, `getConvergents`, `getInterval`, `recursiveFraction`; `simplest_rational_between` |
| `intervals.jl` | `Interval` (exact rational, `+ - *`, exact powers), `ieval` / `evaluate(p, I)` (interval evaluation of polynomials), `sgn_intvl`; `Box2D` (with `Box2D([a, b, c, d])` for Milne's boxes) |
| `numbers.jl` | `gcdNumber`, `lcmNumber`, `toIntegerCoefficients`, `getBitSizeOfCoefficient`, `getBitSizeOfVector`, `serializeVector`, `signCount` |
| `scripts/continued_fraction_demo.jl` | h sabri's demo of the continued-fraction arithmetic |
| `test/` | `runtests.jl`, `continued_fractions.jl` |

## Two representations of real algebraic numbers

`RootOf` (isolating interval, SLV) is the exact representation used for comparisons and sign
evaluation. `ContinuedFraction` (h sabri's AlgebraicNumber) is the continued-fraction
representation, lazily expanded. Conversions: `ContinuedFraction(alpha::RootOf)` and
`continued_fraction(alpha, n)` (exact, from the defining polynomial: `a0 = floor(alpha)`, then
`1/(alpha - a0)` is a root of `reversal(taylor_shift(p, a0))`); `rootof(r)` for a rational,
`to_rational(cf)` for a finite continued fraction.

```julia
using alcyon, alcyon.Arithmetic
using alcyon.Algebra.Polynomials: polyvar
using alcyon.Algebra.Polynomials.RootIsolation: solve_1
x = polyvar(:x)
sq2, sq3 = solve_1(x^2 - 2)[2], solve_1(x^2 - 3)[2]
sq2 < 3//2 < sq3                    # true
sign_at_1(x^2 - 2, sq3)             # 1
continued_fraction(sq2, 5)          # [1, 2, 2, 2, 2]
simplest_rational_between(3//10, 2//5)   # 1//3
```

## Credits

- **SLV** (Julia port, 2026, of the Maple library SLV; the original author is not recorded in its
  source files): `RootOf` and its operations (`rootof.mpl`, `SLV.mpl`), `Interval`
  (`INTERVALs.mpl`, `IntervalPow.mpl`), `simplest_rational_between`. Formerly
  `packages/Algebra/Polynomials/SLV/src/{rootof,intervals,SLV,upoly}.jl`.
- **h sabri** (RootIsolation, https://github.com/hsabri75/rootisolation and the alcyon-lab
  `RootIsolation` branch): `ContinuedFraction` (`AlgebraicNumber.jl`; the branch version, which
  loads, merged with the generator form of the newer version, which did not), the convergents
  (`Vincent.jl`) and the number helpers (`PolynomialUtility.jl`).
- **Christina Katsamaki** (PTOPO, Julia port 2026): `Box2D`.
- Consolidation step 2 (2026): the module, the conversions between the two representations,
  `isless`, `evaluate` at intervals; fixes of `ContinuedFraction(::Array)`, `==`, `isZero`, the
  expansion of a polynomial root and the generator form.
