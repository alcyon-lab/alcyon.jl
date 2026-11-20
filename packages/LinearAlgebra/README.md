# alcyon.LinearAlgebra: Polyhedral Omega

The module `alcyon.LinearAlgebra` is defined in `src/LinearAlgebra.jl` (with the placeholders
in `src/LinearAlgebra/`); this folder holds its algorithms and subpackages.

| File / folder | Contents |
|---|---|
| `polyhedral_omega.jl` | Polyhedral Omega: `MacmahonLifting`, `PolyhedralOmega` (functions of `alcyon.LinearAlgebra`), and the deprecated alias module `alcyon.LinearAlgebra.POGA` |
| `POGASymbolic/` | `alcyon.LinearAlgebra.POGASymbolic`: Polyhedral Omega with Symbolics.jl output, kept side by side |
| `scripts/polyhedral_omega_example.jl` | POGA's example script (written for the standalone POGA package) |
| `test/` | tests (`runtests.jl`, `polyhedral_omega.jl`, `prototype_cases.jl`) |
| `LICENSE.POGA` | POGA's MIT License |

## Usage

```julia
using alcyon
# the solutions of x1 + x2 = 3, x ≥ 0 (an equation is two inequalities A x ≥ b)
cones, fpps, r = alcyon.LinearAlgebra.PolyhedralOmega([1 1; -1 -1], [3, -3])
r   # x1^3 + x1^2*x2 + x1*x2^2 + x2^3 (an AbstractAlgebra fraction)
# with an objective f: one generating function per value of the symbolic apex entry
cones, fpps, rs = alcyon.LinearAlgebra.PolyhedralOmega(A, b, f, [0, 1, 2])
```

The algorithm uses the cones of `alcyon.Geometry` (packages/Geometry/cones.jl):
MacMahon lifting → `EliminateCoordinates` (a signed `CombinationOfCones`) →
`EnumerateFundamentalParallelepiped` → `ComputeRationalFunction`; symbolic apex entries are
`alcyon.Symbolic.Value`s, evaluated with `substitute_cone`.

## Credits

- **İsmail Tapan**: POGA, https://github.com/ismltpn/POGA (MIT License, `LICENSE.POGA`),
  `master` branch up to 2024-03-02, and its `symbolic.jl` branch (`POGASymbolic/`).
- POGA is the finished version of the Polyhedral Omega prototype by **Zafeirakis
  Zafeirakopoulos** (2023-05; Expr support by İsmail Tapan, 2023-10), kept in the git history;
  its test cases are in `test/prototype_cases.jl`.
- Reorganized in consolidation step 1 (2026): the cone code moved to alcyon.Geometry, `Value`
  to alcyon.Symbolic; Polyhedral Omega became a file of alcyon.LinearAlgebra
  (previously the module `alcyon.LinearAlgebra.POGA`, folder `PolyhedralOmega/`).
