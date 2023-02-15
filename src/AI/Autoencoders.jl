using Flux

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
    return new(Flux.RNN(inputSize, outputSize, (x -> x)))
    end

end

