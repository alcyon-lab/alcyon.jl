using Nemo

# H-representation polytopes taken from LattE integrale's own example suite
# (see latte_examples/README.md), turned into blackboxes of the same shape
# as Blackboxes.jl's `hypercube`/`simplex` (ground truth found by brute
# force, honest(pt) = sum_{lattice points w} prod_i pt[i]^w[i]), so they
# can be fed straight into `run_sparse` from main.qmd and compared against
# `latte-count` on the very same input file (see LatteCompare.jl).
#
# LattE's H-representation row convention (both its native format and the
# cddlib .ine format it also reads) is: a row `b a_1 ... a_n` encodes the
# inequality `b + a_1*x_1 + ... + a_n*x_n >= 0` (or an equality, for rows
# listed in a trailing `linearity` line). `nonnegative` lines add implicit
# x_i >= 0 constraints not written out as rows.

"""
    read_latte_hrep(path)

Parse a LattE H-representation file, in either LattE's native format
(no extension, or `.latte`) or cddlib's `.ine` format (LattE reads both
with the same row convention; only the surrounding
`H-representation`/`begin`/`end`/`integer`/filename decoration differs,
which is why filtering to integer tokens plus the `linearity`/
`nonnegative` keywords is enough to handle both with one parser).

Returns `(nvars, rows, linearity, nonneg)` where `rows` is a Vector of
`Vector{Int}` (`b, a_1, ..., a_n`), and `linearity`/`nonneg` are Sets of
1-indexed row/variable numbers.
"""
function read_latte_hrep(path::AbstractString)
    toks = split(read(path, String))
    isint(t) = tryparse(Int, t) !== nothing
    toks = [t for t in toks if isint(t) || t == "linearity" || t == "nonnegative"]
    idx = 1
    nrows = parse(Int, toks[idx]); idx += 1
    ncols = parse(Int, toks[idx]); idx += 1
    nvars = ncols - 1
    rows = Vector{Vector{Int}}()
    for _ in 1:nrows
        push!(rows, [parse(Int, toks[idx+k]) for k in 0:ncols-1])
        idx += ncols
    end
    linearity = Set{Int}()
    nonneg = Set{Int}()
    while idx <= length(toks)
        tag = toks[idx]; idx += 1
        k = parse(Int, toks[idx]); idx += 1
        idxs = [parse(Int, toks[idx+j]) for j in 0:k-1]
        idx += k
        union!(tag == "linearity" ? linearity : nonneg, idxs)
    end
    return nvars, rows, linearity, nonneg
end

"""
    latte_hpolytope(path, bbox; name=basename(path))

Build a Blackboxes.jl-style example from a LattE H-representation file by
brute-force scanning the integer box `bbox` (a Vector of `(lo, hi)` pairs,
one per variable -- a known bounding box for the polytope, found offline
e.g. by LP; see latte_examples/README.md). Only used for polytopes small
enough that this scan is cheap; it is the "obviously correct" ground truth
against which both the sparse method and `latte-count` are checked.
"""
function latte_hpolytope(path::AbstractString, bbox::Vector{Tuple{Int,Int}}; name=basename(path))
    nvars, rows, linearity, _ = read_latte_hrep(path)
    @assert length(bbox) == nvars "bbox has $(length(bbox)) entries, expected $nvars"
    ranges = [lo:hi for (lo, hi) in bbox]
    pts = Vector{Vector{Int}}()
    for idxtuple in Iterators.product(ranges...)
        x = collect(idxtuple)
        ok = true
        for (r, row) in enumerate(rows)
            val = row[1] + sum(row[1+j] * x[j] for j in 1:nvars)
            satisfied = r in linearity ? val == 0 : val >= 0
            if !satisfied
                ok = false
                break
            end
        end
        ok && push!(pts, x)
    end
    honest(pt) = sum(prod(Nemo.QQ(pt[j])^w[j] for j in 1:nvars) for w in pts)
    return (; honest, nvars, exponents=pts, coeffs=ones(Int, length(pts)), name)
end

# alcyon integration: data lives in <repo>/data/GFPolyhedraArithmetic (4 levels up from here)
const LATTE_EXAMPLES_DIR = joinpath(@__DIR__, "..", "..", "..", "..", "data", "GFPolyhedraArithmetic", "deprecated", "latte_examples")

# name, file (relative to latte_examples/), whether it needs `latte-count
# --cdd`, and its bounding box (found offline via LP / by inspection, see
# latte_examples/README.md).
const LATTE_EXAMPLES = [
    (name="example1", file="example1", cdd=false,
        bbox=[(0, 1), (0, 1)]),
    (name="example2", file="example2", cdd=false,
        bbox=[(0, 1), (0, 1)]),
    (name="cube_3", file="cube_3.ine", cdd=true,
        bbox=[(-1, 1), (-1, 1), (-1, 1)]),
    (name="cube_4", file="cube_4.ine", cdd=true,
        bbox=[(-1, 1), (-1, 1), (-1, 1), (-1, 1)]),
    (name="24_cell", file="24_cell", cdd=false,
        bbox=[(-1, 1), (-1, 1), (-1, 1), (-1, 1)]),
    (name="hickerson_10", file="hickerson-10", cdd=false,
        bbox=[(-2, 2), (-2, 2), (-2, 2), (-2, 2), (-1, 2)]),
    (name="garcia", file="garcia", cdd=false,
        bbox=fill((2, 2), 6)),
    (name="birkhoff_4", file="birkhoff-4.latte", cdd=false,
        bbox=fill((0, 1), 16)),
    (name="magic4x4", file="magic4x4", cdd=false,
        bbox=fill((0, 1), 16)),
]

"""
    load_latte_example(entry)

`entry` is one row of `LATTE_EXAMPLES`. Returns `(; ex, path, cdd)` where
`ex` is the Blackboxes.jl-style NamedTuple and `path` is the absolute path
to the original LattE input file (for feeding to `latte-count` directly).
"""
function load_latte_example(entry)
    path = joinpath(LATTE_EXAMPLES_DIR, entry.file)
    ex = latte_hpolytope(path, entry.bbox; name=entry.name)
    return (; ex, path, cdd=entry.cdd)
end
