# alcyon.AI (packages/AI): machine learning in alcyon (Flux).
#   autoencoders.jl       Autoencoder2 (a recurrent layer wrapped as an autoencoder; skeleton)
#   method_selection.jl   method (algorithm) selection: a dense network that predicts the best
#                         method for a problem instance (prepare_data, dense_model, accuracy,
#                         run_experiment, read_data)
# Authors: the AI module and src/AI/Autoencoders.jl first appear in Sena Erdoğan's commit
# c74b82c (2022) of alcyon (Zafeirakis Zafeirakopoulos; the docstrings are Sena Erdoğan's);
# method_selection.jl is jin Hussein's (alcyon-lab/alcyon.jl branch ML-optimal-method, 2022:
# src/ml_optimal_method/combined.jl). Consolidation step 5 (2026): src/AI.jl and
# src/AI/Autoencoders.jl became packages/AI/AI.jl and autoencoders.jl, combined.jl became the
# loadable ml_optimal_method.jl (git mv, then the top-level script part removed), renamed
# method_selection.jl in the concept-placement pass (2026). See doc/src/ai.md (the documentation).

"""
    alcyon.AI

Machine learning (Flux): `Autoencoder2`, and jin Hussein's method-selection experiment ("ML
optimal method"; `prepare_data`, `dense_model`, `accuracy`, `run_experiment`, `read_data`,
`get_data`): a dense network trained to predict the best of four methods from a 101×101 matrix
instance (per-instance algorithm selection).
"""
module AI

    using Flux
    import JSON

    export Autoencoder2

    include("autoencoders.jl")
    include("method_selection.jl")

    println("Using package AI.")
end
