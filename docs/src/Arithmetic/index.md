# Arithmetic

```@meta
CurrentModule = alcyon.Arithmetic
```

`alcyon.Arithmetic` (`src/Arithmetic/`) is exact real arithmetic. It uses the polynomials
of [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md); the root-isolation algorithms of
[`alcyon.Algebra.Polynomials.RootIsolation`](../Algebra/Polynomials/RootIsolation/index.md) return its algebraic numbers.

| File | Contents |
|---|---|
| `real_algebraic_numbers.jl` | [`RootOf`](@ref): a real algebraic number as a square-free integer polynomial and an isolating interval; [`rootof`](@ref), [`refine!`](@ref) (a number of bisections, or `refine!(a; width = w)` to a given width), `width(a)`, `get_*`, [`compare`](@ref) (also `<`, `isless`, `sort`), [`sort_algebraic`](@ref) (stable merge sort by `compare`; formerly PTOPO's `_sortalg`), [`is_equal`](@ref), [`sign_at_1`](@ref) (sign of a univariate polynomial at an algebraic number), [`sign_at_2`](@ref) (of a bivariate polynomial at a point of algebraic numbers), [`compute_rational_in_between`](@ref), printing |
| `continued_fractions.jl` | [`ContinuedFraction`](@ref) (lazy; from integers, rationals, term lists, a generator function, a `RootOf`, and the largest positive root of a polynomial: the `RootOf` of that root, found by `solve_1`, a method defined in `RootIsolation/real_solving.jl`) with Gosper's arithmetic `+ - * /`, [`to_rational`](@ref), [`compute_next_convergent`](@ref), iteration; [`continued_fraction`](@ref) of a rational or of a `RootOf`; [`convergents`](@ref), `getConvergents` (the last two convergents, by `convergents`), `getInterval`, `recursiveFraction`; [`simplest_rational_between`](@ref) |
| `intervals.jl` | [`Interval`](@ref) (exact rational, `+ - *`, exact powers), [`ieval`](@ref) / `evaluate(p, I)` (interval evaluation of polynomials), `sgn_intvl`; [`Box2D`](@ref) (with `Box2D([a, b, c, d])` for Milne's boxes) |
| `numbers.jl` | `gcdNumber`, `lcmNumber`, `toIntegerCoefficients`, [`primitive_integer_vector`](@ref) (the primitive integer vector on the ray of a rational vector; unifies Geometry's `_primitive_integer` and Combinatorics' `_primitive`, concept-placement pass), `getBitSizeOfCoefficient`, `getBitSizeOfVector` (`serializeVector` and `signCount`, here from consolidation step 2 on, are h sabri's names in `RootIsolation.PolynomialUtility` again; deprecated aliases here) |
| `scripts/Arithmetic/continued_fraction_demo.jl` | h sabri's demo of the continued-fraction arithmetic |
| `test/Arithmetic/` | `runtests.jl`, `continued_fractions.jl` |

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

## API

```@docs
Main.alcyon.Arithmetic
```

```@autodocs
Modules = [Main.alcyon.Arithmetic]
Filter = t -> !(t isa Module)
```
