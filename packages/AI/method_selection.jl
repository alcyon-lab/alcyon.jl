# Method selection (jin Hussein's "ML optimal method"): a dense neural network (Flux) that
# predicts the best of four methods for a problem instance given as a 101×101 integer matrix
# and a variable vector (per-instance algorithm selection).
#   prepare_data(matrix, var)    one instance as the flat input vector (101*101 Float64)
#   read_data(path), get_data(path)   the instances from a JSON file (fields "matrix", "var",
#                                "best"), split 3/4 training, 1/4 test
#   dense_model(sizes)           a Chain of Dense layers with softmax
#   accuracy(model, X, y)        the percentage of instances whose best method is predicted
#   run_experiment(X, y, Xt, yt) trains dense models with several optimizers and losses
#
# Part of alcyon.AI (module file packages/AI/AI.jl, which loads Flux and JSON).
# Author: jin Hussein (alcyon-lab/alcyon.jl branch ML-optimal-method, 2022:
# src/ml_optimal_method/combined.jl). Moved here with git mv in consolidation step 5 (2026) as
# ml_optimal_method.jl (renamed method_selection.jl in the concept-placement pass, 2026)
# and made a loadable topic file: the `using` lines (Flux, Statistics, Random, Unicode,
# Parameters, JSON3; only Flux and JSON are used) and the top-level experiment
# (`result = run_experiment(get_data()...)`, which read `jsondata2.json` from the working
# directory at include time) were removed, `read_data` takes the path of the data file, and
# `mean` is a local helper (Statistics is not a dependency of alcyon). The data file
# jsondata2.json is not in the repository. The functions are unchanged except
# `run_experiment`, whose training loop was ported from the implicit-parameter API that Flux
# 0.15 removed (`params`, `Flux.Optimise.update!`, `Flux.reset!`, `ADAM`) to the explicit one
# (`Flux.setup`, the gradient with respect to the model, `Flux.update!`, `Adam`); the models,
# optimizers, losses and epochs are the same. Also fixed there: the accuracy `acc` was local
# to the epoch loop and undefined where the result was collected.

using Flux: onehot, onehotbatch, logitcrossentropy, throttle, onecold
using Flux.Losses: mse

_mean(x) = sum(x) / length(x)      # Statistics.mean (consolidation step 5)

struct Args
    lr::Float64       # learning rate
    hidden_n::Int         # Number of perceptrons in hidden layer
    n_inputs::Int   # Total number of my input 
    throttle::Int        # throttle timeout
end
"""
    prepare_data(matrix, var) -> Vector{Float32}

One instance of the method-selection experiment as a flat input vector: the matrix (rows of
`matrix`) and the variable vector `var` written into a 101×101 grid, flattened (jin Hussein).
"""
function prepare_data(vecvec , var_vec)
    dim1 = length(vecvec)
    dim2 = length(vecvec[1])
    
    #var_vec = push!(var_vec, 0)
    #println(length(var_vec))
    #convert the vector to an array 
    var_arr = zeros(Int64,1, 101)#
    #var_vec = push!(var_vec, 0) #add one ziro if you remove the 0 padding 
    for i in 1:length(var_vec)
        var_arr[1,i] = var_vec[i]
        #println(i)
    end
    #println(length(var_arr))
    my_array = zeros(Int64, 101,101) #im1,ddim2
    for i in 1:dim1
        for j in 1:dim2
            my_array[i,j] = vecvec[i][j]
        end
    end
    #take the transpose of the matrix
    my_array = my_array'
    #add the variable array to the end of the matrix
    my_array = [my_array;var_arr]
    vec_a = []
    x = Vector{Float64}();
    for i in 1:101
        for j in 1:101
            push!(vec_a,(my_array[i,j]))
        end
        #vec_a = [x::Int64 for x in my_array[i]];

    end
    #convert data into float vector
    vec_a = vec(Float64.(vec_a)) 

    #println(typeof(my_array))
    #println(typeof(vec_a))
    #=println(length(my_array))
    println(my_array)
    println(my_array[2,2])=#
    vec_a = [vec_a]
    
    #println(typeof(vec_a))
    return vec_a
end

# consolidation step 5: the path of the data file is an argument (was the hard-coded
# "jsondata2.json" in the working directory, read through globals)
"""
    read_data(path = "jsondata2.json") -> (X, y, Xtest, ytest)

Read the instances of a JSON data file (fields `matrix`, `var`, `best`: the best method of each
instance) and split them into 3/4 training and 1/4 test data, as flat inputs (`prepare_data`)
and one-hot targets. The data file is not in the repository.
"""
function read_data(path::AbstractString = "jsondata2.json")
    data = open(path, "r") do f
        dicttxt = read(f,String)  # file information to string
        JSON.parse(dicttxt)  # parse and transform data
    end
    return  data
end
"""
    get_data(path = "jsondata2.json") -> (X, y, Xtest, ytest)

The data of [`read_data`](@ref) as the matrices Flux trains on (columns are instances).
"""
function get_data(path::AbstractString = "jsondata2.json")
    data = read_data(path)
    X_train = Vector{Vector{Vector{Float64}}}()
    Y_train = Vector{Float64}()
    X_test = Vector{Vector{Vector{Float64}}}()
    Y_test = Vector{Float64}()
    trainlength  =  trunc(Int,length(data) *(3/4))
    testlength = length(data) - trainlength
    for i in 1:trainlength  #length(data)
        X = prepare_data(data[i]["matrix"] ,data[i]["var"] )
        push!(X_train,X)
        push!(Y_train,data[i]["best"])
    end
    for i in trainlength:length(data)  #length(data)
        X = prepare_data(data[i]["matrix"] ,data[i]["var"] )
        push!(X_test,X)
        push!(Y_test,data[i]["best"])
    end
    return X_train , Y_train,X_test,Y_test
end
"""
    dense_model(sizes) -> Flux.Chain

A chain of `Dense` layers with the given layer sizes (input first, output last) and a softmax
output.
"""
function dense_model(L)
   m= Chain([Dense(L[i], L[i+1]) for i in 1:(length(L)-1)]...,softmax)  |> gpu 
   println(m)
   return m
end
"""
    accuracy(model, Xtest, ytest) -> Float64

The fraction of test instances whose predicted class (`argmax` of the model output) is the
one-hot target.
"""
function accuracy(model , XTest , Ytest )
    Y = [Flux.onehot(y, 1:4) for y in Ytest]
    
    vectorOfREsults = Vector{Int32}()
    Y = round.(Int32,Ytest)
    for i in 1:length(XTest)
        out = model(XTest[i][1] )
        #println(  "out = ",out )
        test_result = round.(out)
        a, b = findmax(test_result)
        
        push!(vectorOfREsults, b)
    end
   
    test_error = vectorOfREsults-Y
    found= sum(x->x==0, test_error)

    accuracy = 100*found/length(XTest)
    
    return accuracy

end
"""
    run_experiment(X, y, Xtest, ytest) -> results

jin Hussein's experiment: every dense model of `dense_model` sizes × every optimizer × every
loss function is trained for 3 epochs on `(X, y)` and its `accuracy` on the test data recorded
(ported to the explicit Flux API in consolidation step 5).
"""
function run_experiment(Xs ,Ys , XTest , Ytest)
    Ys = [Flux.onehot(y, 1:4) for y in Ys]
    data = zip(Xs,Ys)
    
    numberOFLabels = 4
    InputSize= 101*101

    #models 
    D33 = dense_model([InputSize,200,200,200,100,numberOFLabels])
    D9_5 = dense_model([InputSize,9,5,numberOFLabels])
    models = [D33]

    #optimizers 
    D01= Descent(0.01)
    A001= Adam(0.001)      # consolidation step 5: was ADAM (renamed Adam in Flux 0.13)
    
    optimizers = [D01,A001]
   
    result =[]
    for model in models
        for optimizer in optimizers
             #losss 
            # consolidation step 5: the losses take the model as their first argument (the
            # explicit API differentiates with respect to the model); they were closures over it
            loss1(m,x,y) = logitcrossentropy(m(x[1]), y)

            loss2(m,x,y)  = sum(mse(m(xi), yi) for (xi, yi) in zip(x, y))
            Losses = [loss1,loss2]
            
            for loss in Losses
                # consolidation step 5: was Flux.reset!(model) (a no-op now) and ps = params(model)
                opt_state = Flux.setup(optimizer, model)
                
                evalcb = () -> @show _mean(loss.(Ref(model),Xs,Ys))
                epochs = 3
                acc = NaN    # consolidation step 5: `acc` was first assigned inside the epoch loop
                             # (local to it), so it was undefined where the result is pushed below
                for epoch in 1:epochs 
                    println(epoch)
                    for d in data

                        # `d` should produce a collection of arguments
                        # to the loss function
                    
                        # Calculate the gradients of the parameters
                        # with respect to the loss function
                        # (consolidation step 5: was Flux.gradient(ps) do loss(d...) end)
                        grads = Flux.gradient(model) do m
                            
                        loss(m, d...)
                        end
                        # Update the parameters based on the chosen
                        # optimiser (opt)
                        # (consolidation step 5: was Flux.Optimise.update!(optimizer, ps, grads))
                        Flux.update!(opt_state, model, grads[1])
                    
                    end
                    acc = accuracy(model ,XTest , Ytest)
                end
                push!(result,[model , loss, optimizer , epochs  , acc])
            end
        end 
    end
     return result

end 
