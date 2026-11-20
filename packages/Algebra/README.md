# alcyon.Algebra

Module file: `Algebra.jl`.

| File / folder | Contents |
|---|---|
| `structures.jl` | `Operation` (with properties `Associative`, `Commutative`, `HasInverses`; `is(op, P)`), `OperationError`, `Semigroup`, `Monoid`, `Group`, `Neutral`, `Ring`, `Field` and their abstract types |
| `symbols.jl` | the number symbols `NN`, `ZZ`, `QQ`, `RR`, `CC` (abstract types, used as tags such as `LinearSystem{ZZ,NN}`) |
| `backends.jl` | delegation to Nemo / AbstractAlgebra: `backend`, `Ring(R)`, `Field(F)`, `ZZ(3)`, `zero(QQ)`, `characteristic`, `elem_type` |
| `rational_functions.jl` | `RationalGeneratingFunction`, `RationalTerm` (consolidation step 4, see below) |
| `Polynomials/` | `alcyon.Algebra.Polynomials`: the polynomial types of alcyon, sparse interpolation, and `RootIsolation` (own README) |
| `test/` | `runtests.jl` runs `rational_functions.jl`; the structures are tested in `test/core/algebra.jl` of the repository |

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

## Rational generating functions

`RationalGeneratingFunction{C}` (`rational_functions.jl`, consolidation step 4) is the one exact
type of alcyon for rational functions of the form

    Σ_k ( Σ_i c_ki x^{a_ki} ) / Π_j (1 − x^{b_kj})        (Laurent exponents a, b ∈ Z^n)

the form of the generating functions of lattice points (of simplicial cones, of polyhedra by
Brion/Barvinok) and of LattE's `.rat` files. Design:

- terms (`RationalTerm`): numerator monomials with exact coefficients `C` (integers,
  rationals, Nemo numbers, `alcyon.Symbolic.Value`), and the denominator vectors `b_j`; the
  function stores its variables (default `x1, …, xn`, the names of POGA's output);
- kept combined: terms with the same denominator multiset merge, equal monomials add up, zero
  coefficients and empty terms disappear (so signed sums of cone generating functions cancel);
  no other simplification, `==` compares these combined forms;
- `+`, `-`, scalar `*`, `*` (products of terms); `evaluate(f, pt)` / `f(pt)`: exact; at a pole
  of single terms (e.g. at `1` for a polytope) the limit along `x_j = pt_j e^{λ_j s}` (Laurent
  expansion in `s`, generic `λ`), a `DomainError` if the sum itself has a pole there;
  `count_lattice_points(f)` = the value at `1`;
- conversions: `to_fraction` (AbstractAlgebra fraction over QQ, POGA's `ComputeRationalFunction`
  output), `to_expression(f, X)` (in given variables, e.g. Symbolics, POGASymbolic's output),
  `latte_string` (LattE syntax, read back by `alcyon.Combinatorics.read_latte_rat`),
  `poga_string` (POGA's `ComputeRationalFunctionStr`), `show`; from a `MultivariatePolynomial`
  or a Dict of monomials.

It replaces POGA's `ComputeRationalFunction` outputs (now compatibility wrappers in
`packages/Geometry/cones.jl`; `generating_function(cone)` returns the new type), POGASymbolic's
`CallableRationalFunction` (now a thin wrapper) and GFPolyhedraArithmetic's
`RatTerm`/`RatFunction` (the LattE parsers, now `alcyon.Combinatorics.read_latte_rat`).

## Credits

- **Zafeirakis Zafeirakopoulos**: alcyon core (2021), `src/Algebra.jl`, `src/Algebra/Structures.jl`,
  `src/Algebra/Symbols.jl` (moved here with `git mv` in consolidation step 2).
- **Sena Erdoğan**: the docstrings of `structures.jl` (2022; her commit `c74b82c` is where these
  files first appear in the history).
- Consolidation step 2 (2026): `backends.jl`; fixes of `Operation` / `is` / `OperationError`,
  `Neutral`, `Ring`/`Field` as wrappers.
- Consolidation step 4 (2026): `rational_functions.jl`, unifying the rational-function outputs of
  POGA and POGASymbolic (**İsmail Tapan**) and the `.rat` representation and printing of
  GFPolyhedraArithmetic (**Betsani**, **Zafeirakis Zafeirakopoulos**).
- For the polynomial code see `Polynomials/README.md`.
