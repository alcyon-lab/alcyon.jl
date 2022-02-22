using Flux

"""
 ```julia
struct Autoencoder2
```
            
- `Autoencoder2(inputSize,outputSize)`
dgfd
"""
struct Autoencoder2


    ae::Any

    function Autoencoder2(inputSize,outputSize)
    return new(Flux.RNN(inputSize, outputSize, (x -> x)))
    end

end

