# alcyon.AI: machine learning

Module file: `AI.jl` (loads Flux and JSON).

| File | Contents |
|---|---|
| `autoencoders.jl` | `Autoencoder2(inputSize, outputSize)`: a recurrent layer (`Flux.RNN`) wrapped as an autoencoder (a skeleton) |
| `ml_optimal_method.jl` | jin Hussein's "ML optimal method": `prepare_data(matrix, var)` (an instance as a flat 101×101 input), `read_data(path)` / `get_data(path)` (instances from a JSON file with the fields `matrix`, `var`, `best`; 3/4 training, 1/4 test), `dense_model(sizes)` (Dense layers with softmax), `accuracy(model, X, y)`, `run_experiment(X, y, Xt, yt)` (dense models × optimizers × losses, 3 epochs each) |
| `test/` | `runtests.jl` runs `autoencoders.jl` and `ml_optimal_method.jl` |

The data file of the experiment (`jsondata2.json`) is not in the repository; `read_data` takes
its path.

## Credits

- The AI module (`src/AI.jl`, `src/AI/Autoencoders.jl`) first appears in **Sena Erdoğan**'s
  commit `c74b82c` (2022) of alcyon (Zafeirakis Zafeirakopoulos); the docstrings are hers. The
  original author of the code is not certain from git alone (see `CREDITS.md`).
- **jin Hussein**: `ml_optimal_method.jl` (the `ML-optimal-method` branch of
  alcyon-lab/alcyon.jl, 2022: `src/ml_optimal_method/combined.jl`).
- Consolidation step 5 (2026): the standard layout (`git mv`); `combined.jl` made a loadable
  topic file (the script part removed, the data path an argument); tests moved from
  `test/core/ai.jl` and `test/ml_optimal_method/` (which had its own environment).
