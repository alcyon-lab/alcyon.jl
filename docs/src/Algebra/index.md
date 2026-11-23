# Algebra

```@meta
CurrentModule = alcyon.Algebra
```

`alcyon.Algebra` (`src/Algebra/`) holds the algebraic structures of alcyon, thin wrappers
of Nemo / AbstractAlgebra, and the rational generating functions used by the cones, Polyhedral
Omega and the lattice-point counting. Its nested module [`Polynomials`](Polynomials/index.md) holds
the polynomial types.

| File / folder | Contents |
|---|---|
| `structures.jl` | [`Operation`](@ref) (with properties `Associative`, `Commutative`, `HasInverses`; `is(op, P)`), `OperationError`, [`Semigroup`](@ref), [`Monoid`](@ref), [`Group`](@ref), [`Neutral`](@ref), [`Ring`](@ref), [`Field`](@ref) and their abstract types |
| `symbols.jl` | the number symbols [`NN`](@ref), [`ZZ`](@ref), [`QQ`](@ref), [`RR`](@ref), [`CC`](@ref) (abstract types, used as tags such as `LinearSystem{ZZ,NN}`); [`AA`](@ref), the algebraic numbers (backend Nemo's `QQBarField()`, 2026); the domains with symbols (parameters) are the values `Symbolic{D}` of [`alcyon.Arithmetic`](../Arithmetic/index.md), e.g. `LinearSystem{Symbolic{ZZ},NN}` (a symbolic right-hand side, 2026); [`QQRat`](@ref) = `Rational{BigInt}`, the values of `QQ` |
| `backends.jl` | delegation to Nemo / AbstractAlgebra: `backend`, `Ring(R)`, `Field(F)`, `ZZ(3)`, `zero(QQ)`, `characteristic`, `elem_type` |
| `rational_functions.jl` | [`RationalGeneratingFunction`](@ref), `RationalTerm` (consolidation step 4, see below), [`common_denominator`](@ref), [`CallableRationalFunction`](@ref) |
| `rational_function_simplification.jl` | simplification and counting by black-box sparse interpolation: [`count_monomials`](@ref), [`laurent_polynomial`](@ref), [`native_simplify_count`](@ref) (Nemo's rational function field, the baseline), [`load_rat_blackbox`](@ref) (GFPolyhedraArithmetic; moved here from alcyon.Combinatorics in the concept-placement pass) |
| `Polynomials/` | [`alcyon.Algebra.Polynomials`](Polynomials/index.md): the polynomial types of alcyon, sparse interpolation, and [`RootIsolation`](Polynomials/RootIsolation/index.md) |
| `test/Algebra/` | `runtests.jl` runs `structures.jl`, `backends.jl` (the root `test/core/algebra.jl` until the concept-placement pass) and `rational_functions.jl` |

## Wrappers of Nemo

The structures are thin wrappers of Nemo / AbstractAlgebra: `backend(ZZ) === Nemo.ZZ`,
`backend(QQ) === Nemo.QQ`, `ZZ(3) == Nemo.ZZ(3)`, `Ring(ZZ)` and `Field(QQ)` wrap the Nemo
rings and delegate `zero`, `one`, `characteristic`, `elem_type`, `(R)(x)` and `in`.
Every function that takes a coefficient ring (e.g. `polynomial_ring`) accepts alcyon's `ZZ`/`QQ`,
a `Ring`/`Field`, a Nemo / AbstractAlgebra ring, or `Integer`/`Rational`.

Extension point: an own implementation defines a subtype of `AbstractRing`/`AbstractField` and
methods of the generic functions (`zero`, `one`, `characteristic`, `(R)(x)`, ...); everything it
does not define falls back to `backend(S)`.

Nemo and AbstractAlgebra export `ZZ`, `QQ`, `Ring`, `Field` and (AbstractAlgebra) `Group`.
`alcyon.Algebra` marks these names `public` but does not export them, so code that uses both
`alcyon.Algebra` and Nemo has no ambiguous names; write `Algebra.ZZ` or
`using alcyon.Algebra: ZZ`. Nemo is imported, never `using`-ed, inside alcyon. `alcyon.ZZ` etc.
still work.

```julia
using alcyon
A = alcyon.Algebra
op = A.Operation(+, (A.Associative, A.Commutative, A.HasInverses))
G = A.Group(Set([0, 1, 2]), op, A.Neutral(0))
A.is(op, A.Associative)          # true
A.Ring(A.ZZ), A.Field(A.QQ)      # wrappers of Nemo.ZZ, Nemo.QQ
A.ZZ(3) + A.ZZ(4)                # Nemo integer 7
```

## Rational generating functions

`RationalGeneratingFunction{C}` (`rational_functions.jl`, consolidation step 4) is the one exact
type of alcyon for rational functions of the form

```math
\sum_k \frac{\sum_i c_{ki}\, x^{a_{ki}}}{\prod_j (1 - x^{b_{kj}})} \qquad (a, b \in \mathbb{Z}^n),
```

the form of the generating functions of lattice points (of simplicial cones, of polyhedra by
Brion/Barvinok) and of LattE's `.rat` files. Design:

- terms (`RationalTerm`): numerator monomials with exact coefficients `C` (integers,
  rationals, Nemo numbers, `alcyon.Arithmetic.Symbolic` values), and the denominator vectors `b_j`; the
  function stores its variables (default `x1, …, xn`, the names of Polyhedral Omega's output);
- kept combined: terms with the same denominator multiset merge, equal monomials add up, zero
  coefficients and empty terms disappear (so signed sums of cone generating functions cancel);
  no other simplification, `==` compares these combined forms;
- `+`, `-`, scalar `*`, `*` (products of terms); `evaluate(f, pt)` / `f(pt)`: exact; at a pole
  of single terms (e.g. at `1` for a polytope) the limit along `x_j = pt_j e^{λ_j s}` (Laurent
  expansion in `s`, generic `λ`), a `DomainError` if the sum itself has a pole there;
  `alcyon.Geometry.count_lattice_points(f)` = the value at `1` (in alcyon.Algebra until the
  concept-placement pass; `alcyon.Algebra.count_lattice_points` remains as a deprecated
  binding); `common_denominator(f)`;
- conversions: `to_fraction` (AbstractAlgebra fraction over QQ), `to_expression(f, X)` (in
  given variables, e.g. Symbolics), [`CallableRationalFunction`](@ref)`(f, X)` (that
  expression, callable with values; moved here from the Symbolics.jl version of the Polyhedral
  Omega implementation in the concept-placement pass),
  `alcyon.Combinatorics.latte_string` (LattE syntax, read back by `read_latte_rat`; here until
  the concept-placement pass, `alcyon.Algebra.latte_string` remains as a deprecated binding),
  [`expression_string`](@ref) (fully parenthesized, every exponent written), `show`; from a `MultivariatePolynomial`
  or a Dict of monomials;
- simplification of a generating function that is a Laurent polynomial (one monomial per
  lattice point) by black-box sparse interpolation (`rational_function_simplification.jl`,
  GFPolyhedraArithmetic): `laurent_polynomial(f)`, `count_monomials(f)`, and the baseline
  `native_simplify_count(f)` in Nemo's rational function field.

It replaces the outputs of `ComputeRationalFunction` and `ComputeRationalFunctionStr` of
İsmail Tapan's Polyhedral Omega implementation (`generating_function(cone)` of
`alcyon.Geometry` returns the new type; the fraction, the expression and the string are its
conversions `to_fraction`, `to_expression`, `expression_string`), the `CallableRationalFunction`
of its Symbolics.jl version (now a thin wrapper, defined here) and GFPolyhedraArithmetic's
`RatTerm`/`RatFunction` (the LattE parsers, now `alcyon.Combinatorics.read_latte_rat`).

```julia
using alcyon
S = alcyon.LinearAlgebra.LinearSystem{alcyon.Algebra.ZZ,alcyon.Algebra.NN}([1 1], [3], [true])   # x1 + x2 = 3
gf = alcyon.LinearAlgebra.solve(S)          # the generating function of the solutions x ≥ 0
alcyon.Geometry.count_lattice_points(gf)    # 4
alcyon.Algebra.to_fraction(gf)              # an AbstractAlgebra fraction
```

## Credits

- **Zafeirakis Zafeirakopoulos**: alcyon core (2021), `src/Algebra.jl`, `src/Algebra/Structures.jl`,
  `src/Algebra/Symbols.jl` (moved here with `git mv` in consolidation step 2).
- **Sena Erdoğan**: the docstrings of `structures.jl` (2022; her commit `c74b82c` is where these
  files first appear in the history).
- Consolidation step 2 (2026): `backends.jl`; fixes of `Operation` / `is` / `OperationError`,
  `Neutral`, `Ring`/`Field` as wrappers.
- Consolidation step 4 (2026): `rational_functions.jl`, unifying the rational-function outputs of
  the Polyhedral Omega implementation and its Symbolics.jl version (**İsmail Tapan**) and the `.rat` representation and printing of
  GFPolyhedraArithmetic (**Betsani**, **Zafeirakis Zafeirakopoulos**).
- **İsmail Tapan**: `CallableRationalFunction` (the Symbolics.jl version of his Polyhedral Omega
  implementation, `src/CallableRationalFunction.jl`),
  in `rational_functions.jl` since the concept-placement pass (2026).
- For the polynomial code see [Polynomials](Polynomials/index.md).

## API

```@autodocs
Modules = [Main.alcyon.Algebra]
```
