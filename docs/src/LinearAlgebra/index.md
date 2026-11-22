# Linear algebra

```@meta
CurrentModule = alcyon.LinearAlgebra
```

`alcyon.LinearAlgebra` (`src/LinearAlgebra/`) holds matrices, linear systems and the
vendored `SmithNormalForm`. Polyhedral Omega, the algorithm that solves linear Diophantine
systems `LinearSystem{ZZ,NN}` by computing the generating function of their non-negative
integer solutions, was here until the concept-placement pass (2026); it is in
[`alcyon.Combinatorics`](../Combinatorics/index.md#Polyhedral-Omega) (the generating function of the
lattice points of a polyhedron), and its steps on cones (`MacmahonLifting`, the elimination)
in [`alcyon.Geometry`](../Geometry/index.md). `solve(S::LinearSystem{ZZ,NN}; output)` (Polyhedral
Omega: the generating function of the solutions) is a method that `alcyon.Combinatorics` adds
to [`solve`](@ref), and `solve(S::LinearSystem{ZZ,NN}, f, values; output)` (integer
optimization) one that [`alcyon.Optimization`](../Optimization/index.md) adds. The old path
`alcyon.LinearAlgebra.MacmahonLifting` is a deprecated binding (see
[Deprecated aliases](../user-guide/deprecated.md)). Since LinearAlgebra no longer needs the
cones it is loaded before `alcyon.Geometry`.

| File / folder | Contents |
|---|---|
| `linear_system.jl` | [`LinearSystem`](@ref)`{C,S}(A, b, e)`: `A x ≥ b` (row `i` an equation when `e[i]`), coefficients in `C`, solutions in `S`; [`solve`](@ref): `solve(::LinearSystem{AbstractField,AbstractField})` is a stub, `solve(::LinearSystem{ZZ,NN})` runs Polyhedral Omega (defined in `alcyon.Combinatorics`) |
| `matrix.jl` | placeholder types [`AbstractAlcyonMatrix`](@ref), [`AbstractAlcyonVector`](@ref), [`AlcyonMatrix`](@ref), [`AlcyonVector`](@ref), [`AbstractSparseMatrix`](@ref) (formerly `AbstractMatrix`, `Matrix`, ..., which shadowed Base's) |
| `symbolic_matrix.jl` | [`SymbolicMatrix`](@ref) (a matrix given by cases) |
| `exact_linear_algebra.jl` | internal helpers of exact linear algebra used by [`alcyon.Geometry`](../Geometry/index.md): `_exact`, `_exact_matrix` (entries as `Rational{BigInt}`), `_rank` (rank by Gaussian elimination over QQ); in `Geometry/cones.jl` until the concept-placement pass |
| `SmithNormalForm/` | [`alcyon.LinearAlgebra.SmithNormalForm`](@ref): the vendored SmithNormalForm.jl (Art; own tests and benchmark), Smith normal forms of integer matrices, used by the cones (fundamental parallelepipeds). Moved here from `packages/SmithNormalForm/` in consolidation step 5; included by `LinearAlgebra.jl` since the concept-placement pass (before, by `src/alcyon.jl` ahead of Geometry; `alcyon.SmithNormalForm` remains as a deprecated binding) |
| `test/LinearAlgebra/` | `matrices.jl`, `linear_systems.jl` (formerly the root `test/core/linearalgebra.jl`), `exact_linear_algebra.jl` |

```julia
using alcyon
L, Al = alcyon.LinearAlgebra, alcyon.Algebra
# x1 + x2 = 2, x ≥ 0 as a linear Diophantine system: (cones, fpps, generating function),
# by Polyhedral Omega (alcyon.Combinatorics)
cones, fpps, r = L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2], [true]))
```

## Smith normal form

!!! warning "Planned removal"
    The vendored SmithNormalForm is scheduled for removal; do not build new code on it.

`alcyon.LinearAlgebra.SmithNormalForm` is a vendored copy of **SmithNormalForm.jl** by **Art**
(wildart), https://github.com/wildart/SmithNormalForm.jl, © 2017. It is a nested module (`SmithNormalForm.jl`, `bezout.jl`, `snf.jl`; tests in
`test/LinearAlgebra/SmithNormalForm/`, the upstream benchmark in `benchmarks/LinearAlgebra/SmithNormalForm/`), used by the cones of `alcyon.Geometry`
(fundamental parallelepipeds) and by Polyhedral Omega. It came with the PO branch as
`packages/SmithNormalForm/` and moved here in consolidation step 5 (2026); the upstream
`Project.toml`, `.travis.yml` and `.gitignore` were dropped (it is not a package here).

The upstream README's example, as used from alcyon:

```julia
using alcyon, LinearAlgebra
SNF = alcyon.LinearAlgebra.SmithNormalForm
M = [2 4 4; -6 6 12; 10 -4 -16]
F = SNF.smith(M)          # Smith normal form: [2 0 0; 0 6 0; 0 0 12]
F.S, F.T                  # unimodular factors
SNF.diagm(F)              # the diagonal matrix
F.S * SNF.diagm(F) * F.T == M
```

## Credits

- **Zafeirakis Zafeirakopoulos**: alcyon core (2021): `src/LinearAlgebra.jl`,
  `src/LinearAlgebra/{Matrix,LinearSystem,SymbolicMatrix}.jl`, moved here with `git mv` in
  consolidation step 2 (`LinearAlgebra.jl`, `matrix.jl`, `linear_system.jl`,
  `symbolic_matrix.jl`). **Gizem Sungu**: the `SymbolicMatrix` of the `gizem` branch, merged
  into `symbolic_matrix.jl` in step 1.
- Consolidation step 2 (2026): the shadowing placeholder types renamed, `LinearSystem`
  constructible, `solve(::LinearSystem{ZZ,NN})` through Polyhedral Omega.
- Polyhedral Omega (İsmail Tapan's implementation and its Symbolics.jl version; the prototype
  by Zafeirakis Zafeirakopoulos) was a file of this module from consolidation step 1 to the
  concept-placement pass; see [Combinatorics](../Combinatorics/index.md#Polyhedral-Omega) for its
  credits.
- **Art** (wildart): SmithNormalForm.jl (`SmithNormalForm/`), vendored.

## API

```@docs
Main.alcyon.LinearAlgebra
Main.alcyon.LinearAlgebra.SmithNormalForm
```

```@autodocs
Modules = [Main.alcyon.LinearAlgebra, Main.alcyon.LinearAlgebra.SmithNormalForm]
Filter = t -> !(t isa Module)
```
