# Functions

```@meta
CurrentModule = alcyon.Functions
```

`alcyon.Functions` (`src/Functions/`) holds functions given by cases: piecewise definitions over
index sets. A [`Case`](@ref) is a value on an index set; the cases of a matrix
(`alcyon.LinearAlgebra.SymbolicMatrix`) are its entries. The module was created in 2026 for these
structures, which were in `alcyon.Symbolic` until that module was dissolved.

| File | Contents |
|---|---|
| `piecewise.jl` | piecewise structures: [`Constraint`](@ref) (an expression and its symbols), [`CaseCondition`](@ref) (a system of constraints; alias `Condition`, not exported), [`CaseValue`](@ref) (an expression with its free variables and bound constants; converts to and from the symbolic values `alcyon.Arithmetic.Symbolic{D}`), [`IndexSet`](@ref) (conditions and the number of indices), [`Case`](@ref) (a value on an index set), `simplify`; constructors `createConstraint`, `createCondition`, `createIndexSet`, `createCaseValue` (alias `createValue`, deprecated); the helper `putUniqElement`. `src/Symbolic/piecewise.jl` until 2026 |
| `scripts/Functions/piecewise_demo.jl` | a demo of the index-set constructors (Gizem Sungu's `src/Test.jl`; `gizem_demo.jl` until the concept-placement pass) |
| `test/Functions/` | `runtests.jl` (the module), `piecewise.jl` (the structures, the constructors, the demo script) |

The module is loaded after [`alcyon.Arithmetic`](../Arithmetic/index.md), whose expression
utilities (`getIndices`, `getSymbols`) find the indices and symbols of the expressions, and
before [`alcyon.LinearAlgebra`](../LinearAlgebra/index.md), whose `SymbolicMatrix` holds `Case`s.

```julia
using alcyon
const F = alcyon.Functions
cond = F.createCondition(F.createConstraint(:(i >= 1)), F.createConstraint(:(j <= i)))
is = F.createIndexSet(cond)                    # the index set 1 ≤ i, j ≤ i: dimension 2
v = F.createCaseValue(:(i + j), [:m])          # the value i + j, with the bound constant m
c = F.Case(v, is)                              # the value on the index set
alcyon.LinearAlgebra.SymbolicMatrix([c], 3, 3) # a 3 × 3 matrix given by this case
```

## Credits

- alcyon's `src/Symbolics.jl` and `src/Symbolics/Piecewise.jl` (`Constraint`, `CaseCondition`,
  `CaseValue`, `IndexSet`, `Case`, `simplify`): first appear in Sena Erdoğan's commit `c74b82c`
  (2022); the original author is not certain from git alone (see
  [Credits](../developer-guide/credits.md)).
- **Gizem Sungu** (gizemsungu): the near-duplicate structures and their constructors,
  `putUniqElement` and the demo, from the `gizem` branch of alcyon-lab/alcyon.jl, 2021
  (`src/Structures.jl`, `src/Init.jl`, `src/Util.jl`, `src/Test.jl`).
- Consolidation step 1 (2026): the two sets of types merged (in `alcyon.Symbolic`); in 2026
  moved here, a new module, when `alcyon.Symbolic` was dissolved (Zafeirakis Zafeirakopoulos).

## API

```@docs
Main.alcyon.Functions
```

```@autodocs
Modules = [Main.alcyon.Functions]
Filter = t -> !(t isa Module)
```
