# Optimization

```@meta
CurrentModule = alcyon.Optimization
```

`alcyon.Optimization` (`src/Optimization/`) is a skeleton: optimization in alcyon is yet
to be written.

| File | Contents |
|---|---|
| `linear_optimization.jl` | linear optimization: empty |
| `test/Optimization/runtests.jl` | checks that the module loads and defines nothing yet |

The module defines no types (no abstract types either) and no functions. The complexes that
alcyon's skeleton put near optimization are in [`alcyon.Geometry`](../Geometry/index.md)
(`complexes.jl`; in `alcyon.Combinatorics` until the concept-placement pass, which keeps the
names `AbstractComplex` and `PolyhedralComplex`).

## Credits

- **Zafeirakis Zafeirakopoulos**: alcyon's skeleton (`src/Optimization.jl`,
  `src/Optimization/LinearOptimization.jl`; both first appear in Sena Erdoğan's commit
  `c74b82c`, 2022, see [Credits](../developer-guide/credits.md)); the PO restructuring (2023) moved the latter to
  `packages/Optimization/LinearOptimization.jl`.
- Consolidation step 5 (2026): the standard layout (`Optimization.jl`,
  `linear_optimization.jl`, git mv).

## API

```@docs
Main.alcyon.Optimization
```

```@autodocs
Modules = [Main.alcyon.Optimization]
Filter = t -> !(t isa Module)
```
