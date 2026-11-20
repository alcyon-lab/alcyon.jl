using BenchmarkTools
using DataFrames

include(joinpath(@__DIR__, "RatParser.jl"))
include(joinpath(@__DIR__, "..", "Code", "Functions.jl"))

"""
    native_simplify_count(rf::RatFunction)

Julia/Nemo's built-in simplification: build `rf`'s sum of rational-function
terms as elements of a `Nemo.rational_function_field`, letting `+` perform
gcd-based cancellation automatically, then count monomials in the reduced
numerator. This is the naive baseline the interpolation-based algorithms
below are designed to outperform.
"""
function native_simplify_count(rf::RatFunction)
    K, xs = rational_function_field(Nemo.QQ, ["x$(i)" for i in 0:rf.nvars-1])
    total = zero(K)
    for term in rf.terms
        numval = sum(prod(xs[j]^e[j] for j in 1:rf.nvars) for e in term.num)
        denval = prod(1 - prod(xs[j]^e[j] for j in 1:rf.nvars) for e in term.den)
        total += numval // denval
    end
    return length(numerator(total))
end

const CUBE_BM_METHODS = [
    "bm_list" => number_of_monomials_bm_list,
    "bm_list2" => number_of_monomials_bm_list2,
    "bm_pol" => number_of_monomials_bm_pol,
    "bm_pol2" => number_of_monomials_bm_pol2,
    "bm_pol3" => number_of_monomials_bm_pol3,
    "bm_pol4" => number_of_monomials_bm_pol4,
]

const CUBE_METHOD_ORDER = ["native"; first.(CUBE_BM_METHODS)]

"""
    run_cube_benchmarks(dims; zero_=4, instances_dir=...)

Benchmark all 7 methods (the built-in `native_simplify_count` baseline plus
the 6 Berlekamp-Massey variants from `Functions.jl`) on the `cube_<dim>.ine.rat`
instances for each dimension in `dims`. Ground truth for the d-cube is `3^d`
lattice points. Returns a long-format `DataFrame` with columns
`dim, method, time_s, bytes, monomials_found, truecount, correct`, where
`time_s`/`bytes` are the minimum-trial time and memory estimate from a single
`@benchmark` run per (dim, method) pair. Reusable for any dimension range as
long as the matching `.rat` files exist in `instances_dir`.
"""
# alcyon integration: data lives in <repo>/data/GFPolyhedraArithmetic (4 levels up from here)
function run_cube_benchmarks(dims; zero_=4,
    instances_dir=joinpath(@__DIR__, "..", "..", "..", "..", "data", "GFPolyhedraArithmetic", "Benchmarks", "instances", "cubes"))
    rows = NamedTuple[]
    for d in dims
            println("Running cube benchmarks for dimension $d...")

        path = joinpath(instances_dir, "cube_$(d).ine.rat")
        isfile(path) || error("missing instance file: $path")
        rf = parse_rat(path)
        box = load_rat_blackbox(path)
        truecount = 3^d

        trial = @benchmark native_simplify_count($rf)
        found = native_simplify_count(rf)
        est = minimum(trial)
        push!(rows, (dim=d, method="native", time_s=est.time / 1e9,
            bytes=est.memory, monomials_found=found,
            truecount=truecount, correct=(found == truecount)))

        for (name, f) in CUBE_BM_METHODS
            trial = @benchmark $f($(box.honest), $(box.nvars), $zero_)
            found = f(box.honest, box.nvars, zero_)[1]
            est = minimum(trial)
            push!(rows, (dim=d, method=name, time_s=est.time / 1e9,
                bytes=est.memory, monomials_found=found,
                truecount=truecount, correct=(found == truecount)))
        end
    end
    return DataFrame(rows)
end
