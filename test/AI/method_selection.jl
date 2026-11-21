# Tests for src/AI/method_selection.jl (method selection: a neural network that predicts the
# best method, Flux). Authors of the tested code: jin Hussein (src/ml_optimal_method/combined.jl
# of the alcyon-lab branch ML-optimal-method); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos. The file was
# test/ml_optimal_method.jl until the concept-placement pass (2026).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# (was test/ml_optimal_method/runtests.jl in its own environment until consolidation step 5)
#
# The file was a script: at top level it did `using Flux: @epochs` (removed from Flux in
# 0.14+) and finally ran `run_experiment(get_data()...)`, which read `jsondata2.json`, a data
# file that is not shipped, so the tests evaluated only its definitions in a sandbox. Since
# consolidation step 5 it is a topic file of alcyon.AI (functions only, the data file is an
# argument of read_data / get_data), so the tests use alcyon.AI directly: prepare_data,
# read_data / get_data (on a temporary JSON file), dense_model and accuracy on tiny synthetic
# data.

using Test
using alcyon
const Flux = alcyon.AI.Flux
const JSON = alcyon.AI.JSON

const M = alcyon.AI

quietly(f) = redirect_stdout(f, devnull)

@testset "method_selection.jl" begin

    @testset "loads as a topic file of alcyon.AI" begin
        # fixed in consolidation step 5: the file loads (it was a script that imported the
        # removed `Flux: @epochs` and ran the experiment on jsondata2.json at include time)
        @test !isdefined(Flux, Symbol("@epochs"))
        @test M.read_data isa Function && hasmethod(M.read_data, Tuple{String})
        @test hasmethod(M.get_data, Tuple{String})
    end

    @testset "definitions" begin
        for f in (:prepare_data, :read_data, :get_data, :dense_model, :accuracy, :run_experiment)
            @test isdefined(M, f)
        end
        a = M.Args(0.01, 10, 101 * 101, 5)
        @test a.lr == 0.01 && a.hidden_n == 10 && a.n_inputs == 10201 && a.throttle == 5
    end

    @testset "read_data / get_data" begin
        inst(k) = Dict("matrix" => [[k, 0], [0, k]], "var" => [k], "best" => mod1(k, 4))
        mktempdir() do dir
            p = joinpath(dir, "jsondata2.json")
            write(p, JSON.json([inst(k) for k in 1:8]))
            data = M.read_data(p)
            @test length(data) == 8 && data[3]["best"] == 3
            Xtr, Ytr, Xte, Yte = M.get_data(p)
            @test length(Xtr) == 6 && Ytr == [1.0, 2.0, 3.0, 4.0, 1.0, 2.0]
            @test length(Xte) == 3 && Yte == [2.0, 3.0, 4.0]      # (the split reuses instance 6)
            @test Xtr[2] == M.prepare_data([[2, 0], [0, 2]], [2])
        end
        @test_throws SystemError M.read_data(joinpath(@__DIR__, "no-such-file.json"))
    end

    @testset "prepare_data" begin
        mat = [[1, 2, 3], [4, 5, 6]]          # 2x3 matrix given as rows
        var = [7, 8, 9]
        out = M.prepare_data(mat, var)
        @test out isa Vector
        @test length(out) == 1
        x = out[1]
        @test x isa Vector{Float64}
        @test length(x) == 101 * 101
        padded = zeros(101, 101)
        padded[1, 1:3] = [1, 2, 3]
        padded[2, 1:3] = [4, 5, 6]
        @test x == vec(padded)                 # column-major flattening of the padded matrix
        @test count(!iszero, x) == 6
        # BUG: var_vec is appended as row 102 of the transposed matrix, but only rows 1:101 are
        # read back, so the variable vector never reaches the network input.
        @test_broken M.prepare_data(mat, var) != M.prepare_data(mat, [0, 0, 0])
        # matrices larger than the hard-coded 101x101 are rejected
        @test_throws BoundsError M.prepare_data([zeros(Int, 102)], [1])
    end

    @testset "dense_model" begin
        m = quietly(() -> M.dense_model([6, 5, 4]))
        @test m isa Flux.Chain
        @test length(m.layers) == 3              # Dense, Dense, softmax
        @test m.layers[1] isa Flux.Dense && size(m.layers[1].weight) == (5, 6)
        @test m.layers[2] isa Flux.Dense && size(m.layers[2].weight) == (4, 5)
        y = m(rand(Float32, 6))
        @test length(y) == 4
        @test sum(y) ≈ 1 atol = 1e-5
        @test all(>=(0), y)
    end

    @testset "accuracy" begin
        # stub "model" that always predicts class 2 (one-hot output)
        model2 = x -> Float32[0.1, 0.9, 0.0, 0.0]
        X = [[zeros(3)], [zeros(3)], [zeros(3)], [zeros(3)]]
        @test M.accuracy(model2, X, [2.0, 2.0, 3.0, 1.0]) == 50.0
        @test M.accuracy(model2, X, [2.0, 2.0, 2.0, 2.0]) == 100.0
        @test M.accuracy(model2, X, [1.0, 3.0, 4.0, 4.0]) == 0.0
        # with a real (tiny) network the result is a percentage
        m = quietly(() -> M.dense_model([3, 4]))
        acc = M.accuracy(m, X, [1.0, 2.0, 3.0, 4.0])
        @test 0.0 <= acc <= 100.0
    end

    @testset "run_experiment (ported to the explicit Flux training API)" begin
        # run_experiment hard-codes a 10201-input network; it trained it with
        # `params(model)` / `Flux.Optimise.update!(opt, ps, grads)` / `ADAM`, the implicit
        # parameter API that Flux 0.15 removed, and failed. Tried on 2 synthetic samples.
        Xs = [M.prepare_data([[1, 0], [0, 1]], [1, 1]), M.prepare_data([[0, 1], [1, 0]], [1, 1])]
        Ys = [1.0, 2.0]
        result = try
            quietly(() -> M.run_experiment(Xs, Ys, Xs, Ys))
        catch e
            @info "run_experiment failed" exception = (e, catch_backtrace())
            nothing
        end
        @test result !== nothing     # fixed in consolidation step 5 (explicit API: setup, gradient, update!)
        if result !== nothing
            @test length(result) == 4                       # 1 model x 2 optimizers x 2 losses
            @test all(r -> r[1] isa Flux.Chain && r[4] == 3 && 0.0 <= r[5] <= 100.0, result)
            @test Set(typeof(r[3]).name.name for r in result) == Set([:Descent, :Adam])
        end
    end
end
