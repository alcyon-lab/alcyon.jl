# AI

```@meta
CurrentModule = alcyon.AI
```

`alcyon.AI` (`src/AI/`) is the machine-learning part of alcyon (it loads Flux and JSON).

| File | Contents |
|---|---|
| `autoencoders.jl` | [`Autoencoder2`](@ref)`(inputSize, outputSize)`: a recurrent layer (`Flux.RNN`) wrapped as an autoencoder (a skeleton) |
| `method_selection.jl` | jin Hussein's method selection ("ML optimal method"; `ml_optimal_method.jl` until the concept-placement pass): [`prepare_data`](@ref)`(matrix, var)` (an instance as a flat 101×101 input), [`read_data`](@ref)`(path)` / [`get_data`](@ref)`(path)` (instances from a JSON file with the fields `matrix`, `var`, `best`; 3/4 training, 1/4 test), [`dense_model`](@ref)`(sizes)` (Dense layers with softmax), [`accuracy`](@ref)`(model, X, y)`, [`run_experiment`](@ref)`(X, y, Xt, yt)` (dense models × optimizers × losses, 3 epochs each) |
| `test/AI/` | `runtests.jl` runs `autoencoders.jl` and `method_selection.jl` |

The data file of the experiment (`jsondata2.json`) is not in the repository; `read_data` takes
its path.

## Credits

- The AI module (`src/AI.jl`, `src/AI/Autoencoders.jl`) first appears in **Sena Erdoğan**'s
  commit `c74b82c` (2022) of alcyon (Zafeirakis Zafeirakopoulos); the docstrings are hers. The
  original author of the code is not certain from git alone (see [Credits](../developer-guide/credits.md)).
- **jin Hussein**: `method_selection.jl` (the `ML-optimal-method` branch of
  alcyon-lab/alcyon.jl, 2022: `src/ml_optimal_method/combined.jl`).
- Consolidation step 5 (2026): the standard layout (`git mv`); `combined.jl` made a loadable
  topic file (the script part removed, the data path an argument); tests moved from
  `test/core/ai.jl` and `test/ml_optimal_method/` (which had its own environment).

## API

```@docs
Main.alcyon.AI
```

```@autodocs
Modules = [Main.alcyon.AI]
Filter = t -> !(t isa Module)
```
