using DataFrames

# Run `latte-count` on one of the LatteExamples.jl input files and compare
# it against our own sparse interpolation (`run_sparse`, defined in
# main.qmd) applied to the brute-force blackbox for the very same
# polytope. Requires the `latte-int` package (`latte-count` on PATH).

"""
    run_latte_count(path; cdd=false)

Shell out to `latte-count` (LattE integrale) on `path`, in a scratch
directory (LattE writes several auxiliary files next to its input, so it
is never run in-place). Returns `(; count, time)`, the reported number of
lattice points and the wall-clock time of the external process.

The final count is printed to stdout as a bare integer -- except for two
LattE quirks: (1) when equalities eliminate some variables, stdout's last
line is preceded by diagnostic matrices of the reduced system, and (2) in
the degenerate case where the polytope is a single point, LattE takes a
different code path that prints "The number of lattice points is N."
straight to stderr instead. Both are handled below.
"""
function run_latte_count(path::AbstractString; cdd::Bool=false)
    mktempdir() do dir
        local_path = joinpath(dir, basename(path))
        cp(path, local_path)
        cmd = cdd ? `latte-count --cdd $local_path` : `latte-count $local_path`
        cmd = Cmd(cmd; dir=dir)
        out, err = IOBuffer(), IOBuffer()
        t = @elapsed run(pipeline(cmd; stdout=out, stderr=err))
        outlines = filter(!isempty, split(String(take!(out)), '\n'))
        count = nothing
        if !isempty(outlines) && occursin(r"^-?\d+$", outlines[end])
            count = parse(Int, outlines[end])
        else
            m = match(r"lattice points is:?\s*(-?\d+)", String(take!(err)))
            m === nothing && error("could not parse latte-count output for $path")
            count = parse(Int, m.captures[1])
        end
        return (; count, time=t)
    end
end

"""
    latte_comparison_table(; trials=3)

Run every example in `LATTE_EXAMPLES` (LatteExamples.jl) through both
`latte-count` and our sparse method (`run_sparse`), and collect a
DataFrame with timings and a correctness check (do the two counts, and
our reconstructed exponent list, all agree?).
"""
function latte_comparison_table(; trials::Int=3)
    rows = DataFrame(name=String[], nvars=Int[], latte_count=Int[], sparse_count=Int[],
        latte_time=Float64[], sparse_time=Float64[], sparse_points=Int[], correct=Bool[])
    for entry in LATTE_EXAMPLES
        loaded = load_latte_example(entry)
        lc = run_latte_count(loaded.path; cdd=loaded.cdd)
        best_lc_time = lc.time
        for _ in 2:trials
            best_lc_time = min(best_lc_time, run_latte_count(loaded.path; cdd=loaded.cdd).time)
        end
        sp = timeit(() -> run_sparse(loaded.ex); trials)
        ok = length(sp.result.exponents) == lc.count &&
             sort(sp.result.exponents) == sort(loaded.ex.exponents)
        push!(rows, (entry.name, loaded.ex.nvars, lc.count, length(sp.result.exponents),
            best_lc_time, sp.time, sp.result.npoints, ok))
    end
    return rows
end
