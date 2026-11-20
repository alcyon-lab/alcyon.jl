# Linear algebra

```@meta
CurrentModule = alcyon.LinearAlgebra
```

`alcyon.LinearAlgebra` (`packages/LinearAlgebra/`) holds linear systems and Polyhedral Omega,
the algorithm that solves linear Diophantine systems by computing the generating function of
their non-negative integer solutions, together with the Symbolics.jl variant `POGASymbolic` and
the vendored `SmithNormalForm`.

| File / folder | Contents |
|---|---|
| `linear_system.jl` | [`LinearSystem`](@ref)`{C,S}(A, b, e)`: `A x ≥ b` (row `i` an equation when `e[i]`), coefficients in `C`, solutions in `S`; [`solve`](@ref) of a `LinearSystem{ZZ,NN}` runs Polyhedral Omega, `solve(::LinearSystem{AbstractField,AbstractField})` is a stub |
| `matrix.jl` | placeholder types [`AbstractAlcyonMatrix`](@ref), [`AbstractAlcyonVector`](@ref), [`AlcyonMatrix`](@ref), [`AlcyonVector`](@ref), [`AbstractSparseMatrix`](@ref) (formerly `AbstractMatrix`, `Matrix`, ..., which shadowed Base's) |
| `symbolic_matrix.jl` | [`SymbolicMatrix`](@ref) (a matrix given by cases) |
| `polyhedral_omega.jl` | Polyhedral Omega: [`MacmahonLifting`](@ref), [`PolyhedralOmega`](@ref), [`polyhedral_omega`](@ref) (the generating function as a `RationalGeneratingFunction`), and the deprecated alias module `alcyon.LinearAlgebra.POGA` |
| `POGASymbolic/` | [`alcyon.LinearAlgebra.POGASymbolic`](@ref): Polyhedral Omega with Symbolics.jl output, kept side by side; its [`POGASymbolic.CallableRationalFunction`](@ref) wraps a `RationalGeneratingFunction` (step 4) |
| `SmithNormalForm/` | [`alcyon.LinearAlgebra.SmithNormalForm`](@ref): the vendored SmithNormalForm.jl (Art, MIT License; own tests and benchmark), Smith normal forms of integer matrices, used by the cones (fundamental parallelepipeds). Included by `src/alcyon.jl` before `alcyon.Geometry` (so also reachable as `alcyon.SmithNormalForm`); moved here from `packages/SmithNormalForm/` in consolidation step 5 |
| `scripts/polyhedral_omega_example.jl` | POGA's example script (written for the standalone POGA package) |
| `scripts/README-po-expr.md` | İsmail Tapan's run notes for the po-expr prototype (the PO branch's `PolyhedralOmega.jl`, `types.jl`, now in the history); was the root `README-ismail.md` |
| `test/` | tests (`runtests.jl`, `polyhedral_omega.jl`, `prototype_cases.jl`) |
| `LICENSE.POGA` | POGA's MIT License |

## Polyhedral Omega

Polyhedral Omega [DBLP:journals/corr/BreuerZ15](@cite) computes the generating function
``\sum_{x} x_1^{x_1} \cdots x_n^{x_n}`` of the non-negative integer solutions of a linear
Diophantine system ``A x \ge b`` (equations as pairs of inequalities) as a signed sum of the
generating functions of simplicial cones: MacMahon lifting → elimination of coordinates (a
signed `CombinationOfCones`) → enumeration of the fundamental parallelepipeds → the rational
generating function. The implementation is İsmail Tapan's POGA
[DBLP:journals/cca/AyyildizDTZ24](@cite), on the cones of [`alcyon.Geometry`](geometry.md).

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

The algorithm uses the cones of `alcyon.Geometry` (`packages/Geometry/cones.jl`):
`MacmahonLifting` → `EliminateCoordinates` (a signed `CombinationOfCones`) →
`EnumerateFundamentalParallelepiped` → `generating_function` (a `RationalGeneratingFunction`;
the signed sum over the cones is the result, converted to POGA's fraction or string by
`PolyhedralOmega`); symbolic apex entries are `alcyon.Symbolic.Value`s, evaluated with
`substitute_cone`.

The five test cases of the Polyhedral Omega prototype whose cones differ from the prototype's
expected ones (cases 11, 12, 14, 18, 21, `@test_broken`) were checked in consolidation step 4:
the signed generating functions of the cones are the same rational function as those of the
expected cones (for some signs, which the cases do not record), so they are equivalent
decompositions (tested at the end of `test/polyhedral_omega.jl`).

## POGASymbolic

`alcyon.LinearAlgebra.POGASymbolic` (`POGASymbolic/`) is POGA's `symbolic.jl` branch: the same
algorithm with Symbolics.jl variables, returning a `CallableRationalFunction` that can be
evaluated at values of its variables. Since consolidation step 1 it uses the shared cones; since
step 4 its rational function wraps an exact `RationalGeneratingFunction`. Its original README
only described how to run the standalone package (`julia --project example.jl`,
`julia --project test/runtests.jl`; the registry `https://github.com/wildart/BoffinStuff.git`
was needed for SmithNormalForm.jl, which is vendored here).

## Smith normal form

`alcyon.LinearAlgebra.SmithNormalForm` is a vendored copy of **SmithNormalForm.jl** by **Art**
(wildart), https://github.com/wildart/SmithNormalForm.jl, © 2017, MIT License (`LICENSE.md` in
its folder). It is a nested module (`SmithNormalForm.jl`, `bezout.jl`, `snf.jl`; tests in
`test/`, the upstream benchmark in `benchmarks/`), used by the cones of `alcyon.Geometry`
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

## API

```@docs
Main.alcyon.LinearAlgebra
Main.alcyon.LinearAlgebra.POGASymbolic
Main.alcyon.LinearAlgebra.SmithNormalForm
```

```@autodocs
Modules = [Main.alcyon.LinearAlgebra, Main.alcyon.LinearAlgebra.POGASymbolic, Main.alcyon.LinearAlgebra.SmithNormalForm]
Filter = t -> !(t isa Module)
```
