# Zafeirakis Zafeirakopoulos, GFPolyhedraArithmetic
# (https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic),
# Benchmarks/run_rational_arithmetic_bench.jl.
# consolidation step 4: this script uses alcyon (the parser is alcyon.Combinatorics, the
# monomial counts alcyon.Algebra.Polynomials; formerly it included RatParser.jl and
# Code/Functions.jl). BenchmarkTools, DataFrames and Primes are dependencies of alcyon, so it
# runs in alcyon's environment, from the repository root:
#   test/jl.sh --project=. benchmarks/Combinatorics/run_rational_arithmetic_bench.jl
using alcyon
using alcyon.Algebra.Polynomials: number_of_monomials_det, number_of_monomials_det2,
    number_of_monomials_rank, number_of_monomials_rank2, number_of_monomials_bm_list,
    number_of_monomials_bm_list2, number_of_monomials_bm_pol, number_of_monomials_bm_pol2,
    number_of_monomials_bm_pol3, number_of_monomials_bm_pol4
using alcyon.Combinatorics: read_latte_rat, load_rat_blackbox, native_simplify_count   # parse_rat is read_latte_rat
const DATA_DIR = joinpath(@__DIR__, "..", "..", "data", "GFPolyhedraArithmetic")

using Primes

# Benchmark the four Ben-Or/Tiwari-style monomial-count routines in
# Code/Functions.jl (number_of_monomials_{det,det2,rank,rank2}) against
# every .rat file under Benchmarks/instances/ (a polytope's lattice-point
# generating function, as an unsimplified sum of rational functions --
# see RatParser.jl and latte_examples/README.md for how these were made).
#
# The blackbox is the honest generating function itself: the algorithms
# treat it as a black box returning values of an (a priori unknown) sparse
# polynomial -- here that polynomial IS the lattice-point count generating
# function, so the number of monomials t the algorithm finds should equal
# the polytope's lattice point count, independently obtained from
# `latte-count`.
#
# Exact rational linear algebra (det/rank of a t x t matrix) does not
# scale to polytopes with thousands of lattice points, so instances whose
# true count exceeds a per-method cutoff are skipped for that method
# (recorded as such) rather than left to run indefinitely; results are
# written incrementally so a partial run is still useful.

# consolidation step 4: the instances are in data/GFPolyhedraArithmetic (they were next to the
# script upstream)
const INSTANCES_DIR = joinpath(DATA_DIR, "Benchmarks", "instances")
const OUT_CSV = joinpath(INSTANCES_DIR, "bench_results.csv")

const DET_CUTOFF = 25     # number_of_monomials_det / det2
const RANK_CUTOFF = 50    # number_of_monomials_rank / rank2

function find_rat_files(root)
    out = String[]
    for (r, _, files) in walkdir(root)
        for f in files
            endswith(f, ".rat") && push!(out, joinpath(r, f))
        end
    end
    sort!(out)
    return out
end

function run_with_timeout(cmd::Cmd, timeout_s::Real)
    out, err = IOBuffer(), IOBuffer()
    proc = run(pipeline(cmd; stdout=out, stderr=err), wait=false)
    t0 = time()
    while process_running(proc)
        if time() - t0 > timeout_s
            kill(proc)
            return (; timed_out=true, out="", err="")
        end
        sleep(0.05)
    end
    return (; timed_out=false, out=String(take!(out)), err=String(take!(err)))
end

function ground_truth_count(srcpath::AbstractString; cdd::Bool=false, timeout_s::Real=30)
    mktempdir() do dir
        local_path = joinpath(dir, basename(srcpath))
        cp(srcpath, local_path)
        cmd = cdd ? `latte-count --cdd $local_path` : `latte-count $local_path`
        cmd = Cmd(cmd; dir=dir)
        r = run_with_timeout(cmd, timeout_s)
        r.timed_out && return nothing
        outlines = filter(!isempty, split(r.out, '\n'))
        if !isempty(outlines) && occursin(r"^-?\d+$", outlines[end])
            return parse(BigInt, outlines[end])
        end
        m = match(r"lattice points is:?\s*(-?\d+)", r.err)
        return m === nothing ? nothing : parse(BigInt, m.captures[1])
    end
end

function call_once(f)
    t0 = time()
    local result
    bytes = @allocated (result = f())
    dt = time() - t0
    return (; time=dt, bytes, result)
end

const METHODS = [
    (:det, number_of_monomials_det, DET_CUTOFF),
    (:det2, number_of_monomials_det2, DET_CUTOFF),
    (:rank, number_of_monomials_rank, RANK_CUTOFF),
    (:rank2, number_of_monomials_rank2, RANK_CUTOFF),
]

csv_escape(s) = '"' * replace(string(s), '"' => "\"\"") * '"'

function main()
    ratfiles = find_rat_files(INSTANCES_DIR)
    println(length(ratfiles), " .rat files found")

    # Resume support: a name counts as done only if it has all 4 method rows,
    # or exactly one terminal row (parse_failed / no_ground_truth). A name
    # left with fewer rows was interrupted mid-instance; drop its partial
    # rows so it gets cleanly reprocessed instead of silently staying
    # incomplete forever.
    done = Set{String}()
    kept_lines = String[]
    if isfile(OUT_CSV)
        by_name = Dict{String,Vector{String}}()
        order = String[]
        for line in eachline(OUT_CSV)
            startswith(line, "name,") && continue
            isempty(line) && continue
            nm = split(line, ",")[1]
            nm = strip(nm, '"')
            if !haskey(by_name, nm)
                by_name[nm] = String[]
                push!(order, nm)
            end
            push!(by_name[nm], line)
        end
        for nm in order
            lines = by_name[nm]
            terminal = length(lines) == 1 && (occursin("parse_failed", lines[1]) || occursin("no_ground_truth", lines[1]))
            if length(lines) == length(METHODS) || terminal
                push!(done, nm)
                append!(kept_lines, lines)
            end
        end
    end

    open(OUT_CSV, "w") do io
        println(io, "name,nvars,truecount,method,time_s,bytes,t_found,correct,status")
        for line in kept_lines
            println(io, line)
        end
        flush(io)
        for (i, ratpath) in enumerate(ratfiles)
            name = relpath(ratpath, INSTANCES_DIR)[1:end-4]
            name in done && continue
            srcpath = ratpath[1:end-4]
            has_src = isfile(srcpath)
            cdd = has_src && endswith(srcpath, ".ine")

            local bb
            try
                bb = load_rat_blackbox(ratpath)
            catch e
                println(io, csv_escape(name), ",,,,,,,,\"parse_failed: $(sprint(showerror, e))\"")
                flush(io)
                println("[$i/$(length(ratfiles))] $name: parse_failed")
                continue
            end

            truecount = has_src ? ground_truth_count(srcpath; cdd=cdd) : nothing
            if truecount === nothing
                println(io, csv_escape(name), ",", bb.nvars, ",,,,,,,\"no_ground_truth\"")
                flush(io)
                println("[$i/$(length(ratfiles))] $name: no ground truth (latte-count failed/timed out)")
                continue
            end

            println("[$i/$(length(ratfiles))] $name: nvars=$(bb.nvars) truecount=$truecount")
            for (mname, fn, cutoff) in METHODS
                if truecount > cutoff
                    println(io, csv_escape(name), ",", bb.nvars, ",", truecount, ",", mname,
                        ",,,,,\"skipped_too_large(cutoff=$cutoff)\"")
                    flush(io)
                    continue
                end
                try
                    r = call_once(() -> fn(bb.honest, bb.nvars, 10))
                    t_found = r.result[1]
                    correct = t_found == truecount
                    println(io, csv_escape(name), ",", bb.nvars, ",", truecount, ",", mname, ",",
                        round(r.time, digits=6), ",", r.bytes, ",", t_found, ",", correct, ",ok")
                    flush(io)
                    println("    $mname: t=$t_found time=$(round(r.time,digits=4))s bytes=$(r.bytes) correct=$correct")
                catch e
                    println(io, csv_escape(name), ",", bb.nvars, ",", truecount, ",", mname,
                        ",,,,,\"error: $(sprint(showerror, e))\"")
                    flush(io)
                    println("    $mname: ERROR $(sprint(showerror, e))")
                end
            end
        end
    end
    println("Done.")
end

main()
