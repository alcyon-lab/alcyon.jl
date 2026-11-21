# Zafeirakis Zafeirakopoulos, GFPolyhedraArithmetic
# (https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic),
# Benchmarks/CubeBenchmarks.jl.
using BenchmarkTools
using DataFrames

# consolidation step 4: this script uses alcyon (the parser is alcyon.Combinatorics, the
# monomial counts alcyon.Algebra.Polynomials; formerly it included RatParser.jl and
# Code/Functions.jl). BenchmarkTools, DataFrames and Primes are dependencies of alcyon, so it
# runs in alcyon's environment, from the repository root:
#   test/jl.sh --project=. benchmarks/Combinatorics/cube_benchmarks.jl
using alcyon
using alcyon.Algebra.Polynomials: number_of_monomials_det, number_of_monomials_det2,
    number_of_monomials_rank, number_of_monomials_rank2, number_of_monomials_bm_list,
    number_of_monomials_bm_list2, number_of_monomials_bm_pol, number_of_monomials_bm_pol2,
    number_of_monomials_bm_pol3, number_of_monomials_bm_pol4
using alcyon.Combinatorics: read_latte_rat, load_rat_blackbox, native_simplify_count   # parse_rat is read_latte_rat
const DATA_DIR = joinpath(@__DIR__, "..", "..", "data", "GFPolyhedraArithmetic")

# native_simplify_count(rf) (Julia/Nemo's built-in simplification, the naive baseline) is now
# alcyon.Combinatorics.native_simplify_count, on a RationalGeneratingFunction (consolidation
# step 4).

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
# alcyon integration: data lives in <repo>/data/GFPolyhedraArithmetic (DATA_DIR)
function run_cube_benchmarks(dims; zero_=4,
    instances_dir=joinpath(DATA_DIR, "Benchmarks", "instances", "cubes"))
    rows = NamedTuple[]
    for d in dims
            println("Running cube benchmarks for dimension $d...")

        path = joinpath(instances_dir, "cube_$(d).ine.rat")
        isfile(path) || error("missing instance file: $path")
        rf = read_latte_rat(path)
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
