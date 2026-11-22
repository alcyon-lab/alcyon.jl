# Symbolic

```@meta
CurrentModule = alcyon.Symbolic
```

`alcyon.Symbolic` (`src/Symbolic/`) holds the symbolic expressions of alcyon. The old
module name `alcyon.Symbolics` is an alias. (This is not the Symbolics.jl package, which
Polyhedral Omega's `output = :symbolics` and `alcyon.Algebra.CallableRationalFunction` use.)

| File | Contents |
|---|---|
| `value.jl` | [`Value`](@ref): a symbolic scalar (a number, `Symbol` or `Expr`, with its free and bound symbols); arithmetic, comparison (numeric only), `substitute`, `evaluate`, `issymbolic`; [`affine_simplify`](@ref), the canonical form of an affine `Value`, and [`affine_form`](@ref), its coefficients and constant (2026) |
| `expressions.jl` | expression utilities: `symbols`, `substitute`, `evaluate`, `getSymbols`, `getIndices`, `getOperations`, `getExpressions`, `isIndex`, `isOperation` |
| `piecewise.jl` | piecewise structures: [`Constraint`](@ref), [`CaseCondition`](@ref) (alias `Condition`), [`CaseValue`](@ref), [`IndexSet`](@ref), [`Case`](@ref), `simplify`; constructors `createConstraint`, `createCondition`, `createIndexSet`, `createCaseValue` (alias `createValue`, deprecated); the helper `putUniqElement` (`Util.jl` until the concept-placement pass) |
| `scripts/Symbolic/piecewise_demo.jl` | a demo of the index-set constructors (Gizem Sungu's `src/Test.jl`; `gizem_demo.jl` until the concept-placement pass) |
| `test/Symbolic/` | tests (`runtests.jl`, `expressions.jl`, `piecewise.jl`), run from the root `test/runtests.jl` |

No method is added to Base functions on Base types: arithmetic on the symbolic part of a
`Value` is done with internal helpers, never with `Base.:+(::Expr, ...)` and the like.

## Symbolic scalars

A `Value` wraps a number, a symbol or an expression and tracks the symbols it contains. It is
the entry type of the symbolic apex of a `PolyhedralCone` in the MacMahon lifting with an
objective (Polyhedral Omega):

```julia
using alcyon.Symbolic
using alcyon.Symbolic: issymbolic, substitute, evaluate   # not exported
a = Value(:a)
v = 2 * a + 3               # Value(:(2a + 3)), free symbols {:a}
issymbolic(v)               # true
evaluate(substitute(v, :a => 5))   # 13
```

## Credits

- **İsmail Tapan**: `Value` and `symbols`/`substitute`, from his Polyhedral Omega
  implementation (https://github.com/ismltpn/POGA), `src/Value.jl` and `src/SubstituteUtils.jl`
  (previously `packages/LinearAlgebra/PolyhedralOmega/src/`).
- **Gizem Sungu** (gizemsungu): expression utilities, the index-set structures and their
  constructors, `putUniqElement` and the demo, from the `gizem` branch of
  alcyon-lab/alcyon.jl, 2021 (`src/Types.jl`, `src/Structures.jl`, `src/Init.jl`,
  `src/Util.jl`, `src/Test.jl`).
- alcyon's `src/Symbolics.jl` and `src/Symbolics/Piecewise.jl`: first appear in Sena
  Erdoğan's commit `c74b82c` (2022); the original author is not certain from git alone (see
  [Credits](../developer-guide/credits.md)).
- Reorganized into this folder in consolidation step 1 (2026): de-pirated `Value`, merged
  the duplicate types, fixed bugs (see the comments marked "consolidation step 1").

## API

```@docs
Main.alcyon.Symbolic
```

```@autodocs
Modules = [Main.alcyon.Symbolic]
Filter = t -> !(t isa Module)
```
