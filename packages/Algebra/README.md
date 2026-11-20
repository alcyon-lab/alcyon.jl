# alcyon.Algebra

Module file: `Algebra.jl`.

| File / folder | Contents |
|---|---|
| `structures.jl` | `Operation` (with properties `Associative`, `Commutative`, `HasInverses`; `is(op, P)`), `OperationError`, `Semigroup`, `Monoid`, `Group`, `Neutral`, `Ring`, `Field` and their abstract types |
| `symbols.jl` | the number symbols `NN`, `ZZ`, `QQ`, `RR`, `CC` (abstract types, used as tags such as `LinearSystem{ZZ,NN}`) |
| `backends.jl` | delegation to Nemo / AbstractAlgebra: `backend`, `Ring(R)`, `Field(F)`, `ZZ(3)`, `zero(QQ)`, `characteristic`, `elem_type` |
| `Polynomials/` | `alcyon.Algebra.Polynomials`: the polynomial types of alcyon and `RootIsolation` (own README) |
| `test/` | the tests of this module are in `test/core/algebra.jl` of the repository |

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

## Credits

- **Zafeirakis Zafeirakopoulos**: alcyon core (2021), `src/Algebra.jl`, `src/Algebra/Structures.jl`,
  `src/Algebra/Symbols.jl` (moved here with `git mv` in consolidation step 2).
- **Sena Erdoğan**: the docstrings of `structures.jl` (2022; her commit `c74b82c` is where these
  files first appear in the history).
- Consolidation step 2 (2026): `backends.jl`; fixes of `Operation` / `is` / `OperationError`,
  `Neutral`, `Ring`/`Field` as wrappers.
- For the polynomial code see `Polynomials/README.md`.
