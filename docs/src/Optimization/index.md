# Optimization

```@meta
CurrentModule = alcyon.Optimization
```

`alcyon.Optimization` (`src/Optimization/`) holds integer optimization by generating
functions: the optimization of a linear objective function `f·x` over the non-negative integer
solutions of a linear Diophantine system, by Polyhedral Omega
[DBLP:journals/corr/BreuerZ15](@cite) with an objective row (İsmail Tapan's implementation,
[DBLP:journals/cca/AyyildizDTZ24](@cite)).

| File | Contents |
|---|---|
| `integer_optimization.jl` | [`solve`](@ref)`(S::LinearSystem{ZZ,NN}, f, values; output)`, a method of `alcyon.LinearAlgebra.solve` (exported here); moved from `alcyon.Combinatorics` in 2026; with a symbolic right-hand side, `solve(S::LinearSystem{Symbolic{ZZ},NN}, f, values; shift, output)` (2026) |
| `test/Optimization/` | `runtests.jl` runs `integer_optimization.jl` and checks the module |

## Integer optimization by Polyhedral Omega

Polyhedral Omega ([Linear algebra](../LinearAlgebra/index.md#Polyhedral-Omega)) computes the
generating function of the solutions `x ∈ ℕ^n` of `S` (`A x ≥ b`, equations where `S.e[i]`).
With an objective `f`, the MacMahon lifting (`alcyon.Geometry.MacmahonLifting(A, b, f, α)`)
gets one more coordinate, `f·x + α`, between the variables and the constraints, with a symbolic
apex entry `α`. The constraint coordinates are eliminated once, symbolically, and the cones are
evaluated at `α = v` for each `v` in `values`. The result for `v` is the generating function in
`n + 1` variables

``F_v = \sum_x x_1^{x_1} \cdots x_n^{x_n} \, x_{n+1}^{f \cdot x + v},``

so its terms in ``x_{n+1}^k`` are the solutions on the level set ``f \cdot x = k - v``: the
extreme values of the objective over the solutions, and the solutions that attain them, can
be read from it. `output` gives each `F_v` as a `RationalGeneratingFunction`
(`:generating_function`, the default), an AbstractAlgebra fraction (`:fraction`), a string
(`:string`) or a Symbolics.jl expression in `x[1:n+1]` (`:symbolics`); `:cones` returns the
symbolic decomposition and, for each value, the fundamental parallelepipeds of the evaluated
cones.

```julia
using alcyon
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Algebra: ZZ, NN
const O = alcyon.Optimization
S = LinearSystem{ZZ,NN}([1 1], [3], [true])     # x1 + x2 = 3, x ≥ 0
F0, F1 = O.solve(S, [1, 2], [0, 1])             # f·x = x1 + 2 x2, shifts α = 0 and 1
# F0 = Σ x1^a x2^b x3^(a + 2b) over the solutions (a, b): (3,0), (2,1), (1,2), (0,3)
alcyon.Algebra.evaluate(F0, [1, 1, 2])          # Σ 2^(f·x) = 8 + 16 + 32 + 64
O.solve(S, [1, 2], [0]; output = :fraction)     # [x1^3 x3^3 + x1^2 x2 x3^4 + x1 x2^2 x3^5 + x2^3 x3^6]
```

### A symbolic right-hand side

For a `LinearSystem{Symbolic{ZZ},NN}` (an integer matrix `A` and a right-hand side `b` with
symbols or expressions in parameters, see
[Polyhedral Omega](../LinearAlgebra/index.md#A-symbolic-right-hand-side)),
`solve(S, f, values; shift = :α, output)` takes a vector of assignments (Dicts): each gives
every parameter of `b` and, optionally, the shift `α` (the symbol `shift`; 0 when not given).
The result for an assignment is `solve(S′, f, [α])` on the `LinearSystem{ZZ,NN}` `S′` with these
values. The elimination is done once: the constraint coordinates are eliminated with guards on
the parameters (inconsistent branches dropped, by Fourier–Motzkin), and the shift, whose
coordinate is never eliminated, needs no guards.

```julia
using alcyon.Arithmetic: Symbolic
S = LinearSystem{Symbolic{ZZ},NN}([1 1], [:t], [true])            # x1 + x2 = t, x ≥ 0
Fs = O.solve(S, [1, 2], [Dict(:t => 3), Dict(:t => 3, :α => 1)])  # = O.solve(LinearSystem{ZZ,NN}([1 1], [3], [true]), [1, 2], [0, 1])
alcyon.Algebra.evaluate(Fs[1], [1, 1, 2])                         # 8 + 16 + 32 + 64
```

## Credits

- **İsmail Tapan**: the objective variant of Polyhedral Omega (his implementation,
  https://github.com/ismltpn/POGA, and its Symbolics.jl version, the `symbolic.jl` branch),
  merged into alcyon's Polyhedral Omega in the concept-placement pass and moved here as
  `solve(S, f, values)` in 2026 (Zafeirakis Zafeirakopoulos).
- **Zafeirakis Zafeirakopoulos**: alcyon's skeleton (`src/Optimization.jl`,
  `src/Optimization/LinearOptimization.jl`; both first appear in Sena Erdoğan's commit
  `c74b82c`, 2022, see [Credits](../developer-guide/credits.md)); the PO restructuring (2023) moved the latter to
  `packages/Optimization/LinearOptimization.jl`.
- Consolidation step 5 (2026): the standard layout (`Optimization.jl`,
  `linear_optimization.jl`, git mv). The empty placeholder `linear_optimization.jl` was removed
  in 2026, when the module got its first content (`integer_optimization.jl`).

## API

```@docs
Main.alcyon.Optimization
```

```@autodocs
Modules = [Main.alcyon.Optimization]
Filter = t -> !(t isa Module)
```
