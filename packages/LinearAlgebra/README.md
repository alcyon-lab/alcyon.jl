# alcyon.LinearAlgebra: linear systems and Polyhedral Omega

Module file: `LinearAlgebra.jl` (moved from `src/LinearAlgebra.jl` in consolidation step 2).

| File / folder | Contents |
|---|---|
| `linear_system.jl` | `LinearSystem{C,S}(A, b, e)`: `A x ≥ b` (row `i` an equation when `e[i]`), coefficients in `C`, solutions in `S`; `solve(::LinearSystem{ZZ,NN})` runs Polyhedral Omega, `solve(::LinearSystem{AbstractField,AbstractField})` is a stub |
| `matrix.jl` | placeholder types `AbstractAlcyonMatrix`, `AbstractAlcyonVector`, `AlcyonMatrix`, `AlcyonVector`, `AbstractSparseMatrix` (formerly `AbstractMatrix`, `Matrix`, ..., which shadowed Base's) |
| `symbolic_matrix.jl` | `SymbolicMatrix` (a matrix given by cases) |
| `polyhedral_omega.jl` | Polyhedral Omega: `MacmahonLifting`, `PolyhedralOmega`, `polyhedral_omega` (the generating function as a `RationalGeneratingFunction`; functions of `alcyon.LinearAlgebra`), and the deprecated alias module `alcyon.LinearAlgebra.POGA` |
| `POGASymbolic/` | `alcyon.LinearAlgebra.POGASymbolic`: Polyhedral Omega with Symbolics.jl output, kept side by side; its `CallableRationalFunction` wraps a `RationalGeneratingFunction` (step 4) |
| `SmithNormalForm/` | `alcyon.LinearAlgebra.SmithNormalForm`: the vendored SmithNormalForm.jl (Art, MIT License; own README, tests and benchmark), Smith normal forms of integer matrices, used by the cones (fundamental parallelepipeds). Included by `src/alcyon.jl` before `alcyon.Geometry` (so also reachable as `alcyon.SmithNormalForm`); moved here from `packages/SmithNormalForm/` in consolidation step 5 |
| `scripts/polyhedral_omega_example.jl` | POGA's example script (written for the standalone POGA package) |
| `scripts/README-po-expr.md` | İsmail Tapan's run notes for the po-expr prototype (the PO branch's `PolyhedralOmega.jl`, `types.jl`, now in the history); was the root `README-ismail.md` |
| `test/` | tests (`runtests.jl`, `polyhedral_omega.jl`, `prototype_cases.jl`) |
| `LICENSE.POGA` | POGA's MIT License |

## Usage

```julia
using alcyon
L, Al = alcyon.LinearAlgebra, alcyon.Algebra
# x1 + x2 = 2, x ≥ 0 as a linear Diophantine system: (cones, fpps, generating function)
cones, fpps, r = L.solve(L.LinearSystem{Al.ZZ,Al.NN}([1 1], [2], [true]))
# the solutions of x1 + x2 = 3, x ≥ 0 (an equation is two inequalities A x ≥ b)
cones, fpps, r = alcyon.LinearAlgebra.PolyhedralOmega([1 1; -1 -1], [3, -3])
r   # x1^3 + x1^2*x2 + x1*x2^2 + x2^3 (an AbstractAlgebra fraction)
# with an objective f: one generating function per value of the symbolic apex entry
cones, fpps, rs = alcyon.LinearAlgebra.PolyhedralOmega(A, b, f, [0, 1, 2])
# the generating function as an alcyon.Algebra.RationalGeneratingFunction (consolidation step 4)
gf = alcyon.LinearAlgebra.polyhedral_omega([1 1; -1 -1], [3, -3])
alcyon.Algebra.count_lattice_points(gf)   # 4 solutions
```

The algorithm uses the cones of `alcyon.Geometry` (packages/Geometry/cones.jl):
MacMahon lifting → `EliminateCoordinates` (a signed `CombinationOfCones`) →
`EnumerateFundamentalParallelepiped` → `generating_function` (a `RationalGeneratingFunction`;
the signed sum over the cones is the result, converted to POGA's fraction or string by
`PolyhedralOmega`); symbolic apex entries are `alcyon.Symbolic.Value`s, evaluated with
`substitute_cone`.

The five test cases of the Polyhedral Omega prototype whose cones differ from the prototype's
expected ones (cases 11, 12, 14, 18, 21, `@test_broken`) were checked in consolidation step 4:
the signed generating functions of the cones are the same rational function as those of the
expected cones (for some signs, which the cases do not record), so they are equivalent
decompositions (tested at the end of `test/polyhedral_omega.jl`).

## Credits

- **Zafeirakis Zafeirakopoulos**: alcyon core (2021): `src/LinearAlgebra.jl`,
  `src/LinearAlgebra/{Matrix,LinearSystem,SymbolicMatrix}.jl`, moved here with `git mv` in
  consolidation step 2 (`LinearAlgebra.jl`, `matrix.jl`, `linear_system.jl`,
  `symbolic_matrix.jl`). **Gizem Sungu**: the `SymbolicMatrix` of the `gizem` branch, merged
  into `symbolic_matrix.jl` in step 1.
- Consolidation step 2 (2026): the shadowing placeholder types renamed, `LinearSystem`
  constructible, `solve(::LinearSystem{ZZ,NN})` through Polyhedral Omega.

- **İsmail Tapan**: POGA, https://github.com/ismltpn/POGA (MIT License, `LICENSE.POGA`),
  `master` branch up to 2024-03-02, and its `symbolic.jl` branch (`POGASymbolic/`).
- POGA is the finished version of the Polyhedral Omega prototype by **Zafeirakis
  Zafeirakopoulos** (2023-05; Expr support by İsmail Tapan, 2023-10), kept in the git history;
  its test cases are in `test/prototype_cases.jl`.
- Consolidation step 4 (2026): the generating functions are `RationalGeneratingFunction`s
  (`polyhedral_omega`; `CallableRationalFunction` of POGASymbolic wraps one).
- Reorganized in consolidation step 1 (2026): the cone code moved to alcyon.Geometry, `Value`
  to alcyon.Symbolic; Polyhedral Omega became a file of alcyon.LinearAlgebra
  (previously the module `alcyon.LinearAlgebra.POGA`, folder `PolyhedralOmega/`).
- **Art** (wildart): SmithNormalForm.jl (`SmithNormalForm/`, MIT License), vendored.
- **İsmail Tapan**: `scripts/README-po-expr.md` (po-expr, 2023).
