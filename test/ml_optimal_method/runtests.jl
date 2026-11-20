# Tests for src/ml_optimal_method/combined.jl (neural network that predicts the best method,
# uses Flux + Parameters + JSON/JSON3).
# Original author: jin Hussein
#
# Run:   test/jl.sh --project=test/ml_optimal_method test/ml_optimal_method/runtests.jl
#
# The file is a script: at top level it does `using Flux: @epochs` (removed from Flux in
# 0.14+) and finally runs `run_experiment(get_data()...)`, which reads `jsondata2.json`, a
# data file that is not shipped. So:
#   1. we check whether the file loads as is (it does not -> @test_broken);
#   2. we evaluate only its function/struct definitions (skipping the `@epochs` import and the
#      final top-level experiment) in a sandbox module, and test prepare_data, dense_model and
#      accuracy on tiny synthetic data. No file is read.

using Test
using Flux

const COMBINED = normpath(joinpath(@__DIR__, "..", "..", "src", "ml_optimal_method", "combined.jl"))

module MLLoadSandbox end
module MLSandbox end

quietly(f) = redirect_stdout(f, devnull)

# Evaluate everything but the removed `@epochs` import and the non-definition top-level code.
function load_definitions!(mod::Module, path::String)
    ast = Meta.parseall(read(path, String); filename = path)
    for ex in ast.args
        ex isa LineNumberNode && continue
        s = string(ex)
        occursin("@epochs", s) && continue                       # `using Flux: @epochs`
        if Meta.isexpr(ex, :(=)) && !Meta.isexpr(ex.args[1], :call)
            continue                                             # result = run_experiment(get_data()...)
        end
        Meta.isexpr(ex, :for) && continue                        # for r in result ... end
        Core.eval(mod, ex)
    end
end

@testset "ml_optimal_method/combined.jl" begin

    @testset "file loads as is" begin
        err = try
            quietly(() -> Base.include(MLLoadSandbox, COMBINED)); nothing
        catch e
            e
        end
        # BUG: the script imports `Flux: @epochs`, which Flux removed (Julia 1.12 only warns
        # "Imported binding Flux.@epochs was undeclared"), and then, at top level, runs the
        # experiment on the data file `jsondata2.json` (relative to the cwd), which is not
        # shipped, so loading the file fails.
        @test_broken err === nothing
        @test err isa LoadError && err.error isa SystemError && occursin("jsondata2.json", err.error.prefix)
        @test !isdefined(Flux, Symbol("@epochs"))
    end

    load_definitions!(MLSandbox, COMBINED)
    M = MLSandbox

    @testset "definitions" begin
        for f in (:prepare_data, :read_data, :get_data, :dense_model, :accuracy, :run_experiment)
            @test isdefined(M, f)
        end
        a = M.Args(0.01, 10, 101 * 101, 5)
        @test a.lr == 0.01 && a.hidden_n == 10 && a.n_inputs == 10201 && a.throttle == 5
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

    @testset "run_experiment (old Flux implicit-params training API)" begin
        # run_experiment hard-codes a 10201-input network and trains it with
        # `params(model)` / `Flux.Optimise.update!(opt, ps, grads)` / `ADAM`, the implicit
        # parameter API that Flux 0.15+ removed. Tried on 2 synthetic samples.
        Xs = [M.prepare_data([[1, 0], [0, 1]], [1, 1]), M.prepare_data([[0, 1], [1, 0]], [1, 1])]
        Ys = [1.0, 2.0]
        ok = try
            quietly(() -> M.run_experiment(Xs, Ys, Xs, Ys)); true
        catch e
            @info "run_experiment failed" exception = (e, nothing)
            false
        end
        # BUG: training loop uses the removed implicit-parameter Flux API.
        @test_broken ok
    end
end
