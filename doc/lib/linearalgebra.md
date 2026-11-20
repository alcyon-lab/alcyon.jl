# Linear Algebra

Linear Algebra description

## Linear System

`LinearSystem{C,S}(A, b, e)`: `A x ≥ b` (row `i` an equation when `e[i]`); `solve` of a
`LinearSystem{ZZ,NN}` runs Polyhedral Omega. See
[packages/LinearAlgebra/README.md](../../packages/LinearAlgebra/README.md).

## Matrix

Placeholder types `AbstractAlcyonMatrix`, `AlcyonMatrix`, `AlcyonVector` (they no longer shadow
Base's `Matrix` / `Vector`).

## Symbolic Matrix