# Algebra

Algebra description

## Structures

```@docs
alcyon.Algebra.Associative
alcyon.Algebra.Commutative
alcyon.Algebra.HasInverses
alcyon.Algebra.OperationProperty
alcyon.Algebra.Operation
alcyon.Algebra.Semigroup
```

## Symbols

`NN`, `ZZ`, `QQ`, `RR`, `CC` (`ZZ` and `QQ` are public but not exported, since Nemo exports the
same names). The structures are thin wrappers of Nemo / AbstractAlgebra: see `backend`,
`Ring(R)`, `Field(F)` and [packages/Algebra/README.md](../../packages/Algebra/README.md).

## Polynomials

`alcyon.Algebra.Polynomials`: `UnivariatePolynomial`, `MultivariatePolynomial` (backed by Nemo /
AbstractAlgebra), `polynomial_ring`, `polyvar`; root isolation in
`alcyon.Algebra.Polynomials.RootIsolation`. See
[packages/Algebra/Polynomials/README.md](../../packages/Algebra/Polynomials/README.md).

## Arithmetic

`alcyon.Arithmetic`: real algebraic numbers (`RootOf`), continued fractions, exact intervals.
See [packages/Arithmetic/README.md](../../packages/Arithmetic/README.md).
