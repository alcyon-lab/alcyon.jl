# Zafeirakis Zafeirakopoulos, GFPolyhedraArithmetic
# (https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic),
# Benchmarks/run_cube_bench.jl.
# consolidation step 4: this script uses alcyon (the parser is alcyon.Combinatorics, the
# monomial counts alcyon.Algebra.Polynomials; formerly it included RatParser.jl and
# Code/Functions.jl). BenchmarkTools, DataFrames and Primes are dependencies of alcyon, so it
# runs in alcyon's environment, from the repository root:
#   test/jl.sh --project=. benchmarks/Combinatorics/run_cube_bench.jl
using alcyon
using alcyon.Algebra.Polynomials: number_of_monomials_det, number_of_monomials_det2,
    number_of_monomials_rank, number_of_monomials_rank2, number_of_monomials_bm_list,
    number_of_monomials_bm_list2, number_of_monomials_bm_pol, number_of_monomials_bm_pol2,
    number_of_monomials_bm_pol3, number_of_monomials_bm_pol4
using alcyon.Combinatorics: read_latte_rat, load_rat_blackbox, native_simplify_count   # parse_rat is read_latte_rat
const DATA_DIR = joinpath(@__DIR__, "..", "..", "data", "GFPolyhedraArithmetic")

# Dedicated sweep over the cube_2 .. cube_13 family (Benchmarks/instances/cubes/),
# the hypercube [-1,1]^dim: true lattice point count 3^dim. Unlike the general
# instance sweep (run_rational_arithmetic_bench.jl), which applies one small
# global cutoff so it can get through ~150 unrelated polytopes, here we push
# each of the four methods independently, in increasing dimension, until its
# own time budget is exceeded -- since time is monotonic in dimension for a
# fixed method, that one crossing point is all we need to know where to stop.

# alcyon integration: data lives in <repo>/data/GFPolyhedraArithmetic (DATA_DIR)
const INSTANCES_DIR = joinpath(DATA_DIR, "Benchmarks", "instances", "cubes")
const OUT_CSV = joinpath(DATA_DIR, "Benchmarks", "instances", "cube_bench_results.csv")
const TIME_BUDGET = 60.0  # seconds; stop a method once a call exceeds this

const METHODS = [
    (:det, number_of_monomials_det),
    (:det2, number_of_monomials_det2),
    (:rank, number_of_monomials_rank),
    (:rank2, number_of_monomials_rank2),
    (:bm_list2, number_of_monomials_bm_list2),
    (:bm_pol2, number_of_monomials_bm_pol2),
]

function call_once(f)
    t0 = time()
    local result
    bytes = @allocated (result = f())
    dt = time() - t0
    return (; time=dt, bytes, result)
end

function main()
    dims = 2:7
    open(OUT_CSV, "w") do io
        println(io, "dim,truecount,method,time_s,bytes,t_found,correct")
        for (mname, fn) in METHODS
            for dim in dims
                path = joinpath(INSTANCES_DIR, "cube_$dim.ine.rat")
                isfile(path) || continue
                bb = load_rat_blackbox(path)
                truecount = 3^dim
                r = call_once(() -> fn(bb.honest, bb.nvars, 10))
                t_found = r.result[1]
                correct = t_found == truecount
                println(io, dim, ",", truecount, ",", mname, ",", round(r.time, digits=6), ",",
                    r.bytes, ",", t_found, ",", correct)
                flush(io)
                println("$mname dim=$dim: t=$t_found time=$(round(r.time,digits=4))s correct=$correct")
                if r.time > TIME_BUDGET
                    println("$mname: exceeded $(TIME_BUDGET)s budget at dim=$dim, stopping this method")
                    break
                end
            end
        end
    end
    println("Done.")
end

main()
