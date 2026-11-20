# alcyon.Optimization

Optimization in alcyon: a skeleton. Module file: `Optimization.jl`.

| File | Contents |
|---|---|
| `linear_optimization.jl` | linear optimization: empty |
| `test/runtests.jl` | checks that the module loads and defines nothing yet |

The module defines no types (no abstract types either) and no functions. The complexes that
alcyon's skeleton put near optimization are in `alcyon.Combinatorics` (`complexes.jl`).

## Credits

- **Zafeirakis Zafeirakopoulos**: alcyon's skeleton (`src/Optimization.jl`,
  `src/Optimization/LinearOptimization.jl`; both first appear in Sena Erdoğan's commit
  `c74b82c`, 2022, see `CREDITS.md`); the PO restructuring (2023) moved the latter to
  `packages/Optimization/LinearOptimization.jl`.
- Consolidation step 5 (2026): the standard layout (`Optimization.jl`,
  `linear_optimization.jl`, git mv).
