# Autoencoders: `Autoencoder2`, a recurrent layer (Flux.RNN) wrapped as an autoencoder.
#
# Part of alcyon.AI (module file packages/AI/AI.jl, which loads Flux). Origin: src/AI/
# Autoencoders.jl of alcyon, first in Sena Erdoğan's commit c74b82c (2022; the docstring is
# hers; the original author of the code is not certain from git alone, see CREDITS.md).
# Moved here with git mv in consolidation step 5 (2026). Still a skeleton.

"""
 ```julia
struct Autoencoder2
```

***description of struct Autoencoder2***

- `ae::Any`
***description of ae***

- `function Autoencoder2(inputSize,outputSize)`
***description of function Autoencoder2***
"""
struct Autoencoder2

    ae::Any

    function Autoencoder2(inputSize,outputSize)
    # consolidation step 5: Flux >= 0.15 builds a recurrent layer as RNN(in => out, σ); the
    # call was Flux.RNN(inputSize, outputSize, (x -> x)), a MethodError with current Flux
    return new(Flux.RNN(inputSize => outputSize, (x -> x)))
    end

end

