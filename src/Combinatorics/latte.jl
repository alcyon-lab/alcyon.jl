# LattE file formats: the `.rat` generating functions (from `latte-count
# --multivariate-generating-function`) and the H-representation input files.
#
# Part of alcyon.Combinatorics (module file src/Combinatorics/Combinatorics.jl). (A future
# alcyon IO concept for file formats may take this file over.) Authors and origin:
#  - Betsani (git name; the email suggests Eugenia Betsani) and Zafeirakis Zafeirakopoulos,
#    GFPolyhedraArithmetic (https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic):
#      * Benchmarks/RatParser.jl (this file is that one, moved with git mv in consolidation
#        step 4): split_depth0, strip_outer_parens, ATOM_RE, parse_monomial, parse_rat,
#        evaluate, load_rat_blackbox; coefficient 1 only (`--no-decomposition` output). Since
#        the concept-placement pass (2026) parse_monomial and parse_rat, GFPolyhedraArithmetic's
#        names, are defined in its alias module (compat.jl), and load_rat_blackbox of a
#        RationalGeneratingFunction is in alcyon.Algebra (rational_function_simplification.jl);
#        the path method stays here;
#      * Code/becnhmarks/methods/BoT.jl and BoTNemo.jl (in the history): the
#        second parser, with signed integer coefficients (`(-N)*monomial` atoms, LattE's
#        Barvinok decomposition output): COEF_RE and the signed parse_monomial (here
#        parse_signed_monomial);
#      * deprecated/LatteExamples.jl (in the history): read_latte_hrep.
#    (The old files were in packages/Combinatorics/archive/ until the clean-up of 2026.)
#  - Consolidation step 4 (2026): the two parsers merged into one (signed and rational
#    coefficients, terms without a denominator, the zero function); it produces alcyon's
#    RationalGeneratingFunction (alcyon.Algebra), whose `evaluate` replaces RatParser's and
#    BoT's; read_latte_rat / parse_latte_rat / write_latte_rat and latte_polytope are new;
#    latte_string, the writer, was in src/Algebra/rational_functions.jl until the
#    concept-placement pass.
#
# The `.rat` format: an UNSIMPLIFIED sum of rational functions (one per cone of the
# decomposition), `Σ_k (Σ_i c_ki x^{num_ki}) / Π_j (1 - x^{den_kj})` in the variables
# x[0], x[1], …; a coefficient is a numeric atom `(-N)` or `N` in a numerator summand (a bare
# monomial means coefficient 1). We parse this into plain numeric data (exponent vectors)
# rather than building and JIT-compiling a Julia expression from the source text -- for
# instances with thousands of monomials the latter is far too slow to compile (RatParser.jl).

export read_latte_rat, parse_latte_rat, write_latte_rat, latte_string, load_rat_blackbox,
    read_latte_hrep, latte_polytope

# Split `s` on single-char `sep`, only where parenthesis depth is 0.
# (GFPolyhedraArithmetic, RatParser.jl)
function split_depth0(s::AbstractString, sep::Char)
    parts = String[]
    depth = 0
    buf = IOBuffer()
    for c in s
        if c == '('
            depth += 1
            write(buf, c)
        elseif c == ')'
            depth -= 1
            write(buf, c)
        elseif c == sep && depth == 0
            push!(parts, String(take!(buf)))
        else
            write(buf, c)
        end
    end
    push!(parts, String(take!(buf)))
    return parts
end

# (GFPolyhedraArithmetic, RatParser.jl)
function strip_outer_parens(s::AbstractString)
    if !(startswith(s, "(") && endswith(s, ")"))
        return s
    end
    depth = 0
    for (i, c) in enumerate(s)
        depth += c == '(' ? 1 : c == ')' ? -1 : 0
        if depth == 0
            return i == lastindex(s) ? s[2:end-1] : s
        end
    end
    return s
end

# (GFPolyhedraArithmetic, RatParser.jl and BoT.jl; COEF_RE extended to rationals N/M in
# consolidation step 4)
const ATOM_RE = r"^x\[(\d+)\](?:\^\(?(-?\d+)\)?)?$"
const COEF_RE = r"^\(?(-?\d+)(?:/(\d+))?\)?$"

"""
    parse_signed_monomial(s, nvars) -> (coef, exponents)

Parse a `*`-separated numerator summand into its coefficient (the product of its numeric
atoms, 1 if there is none; a `Rational{BigInt}`) and its exponent vector. From
GFPolyhedraArithmetic, Code/becnhmarks/methods/BoT.jl (`parse_monomial`, signed version).
"""
function parse_signed_monomial(s::AbstractString, nvars::Int)
    e = zeros(Int, nvars)
    coef = one(Rational{BigInt})
    s == "1" && return (coef, e)
    if startswith(s, "-")          # a leading minus sign (consolidation step 4)
        c, e = parse_signed_monomial(s[2:end], nvars)
        return (-c, e)
    end
    for atom in split(s, "*")
        m = match(ATOM_RE, atom)
        if m !== nothing
            idx = parse(Int, m.captures[1])
            ex = m.captures[2] === nothing ? 1 : parse(Int, m.captures[2])
            e[idx+1] += ex
            continue
        end
        cm = match(COEF_RE, atom)
        cm === nothing && error("could not parse monomial atom: $atom (in $s)")
        coef *= parse(BigInt, cm.captures[1]) // (cm.captures[2] === nothing ? 1 : parse(BigInt, cm.captures[2]))
    end
    return (coef, e)
end

"""
    parse_latte_rat(text; vars = nothing) -> RationalGeneratingFunction

Parse a generating function in LattE's `.rat` syntax (see the header of this file); the
coefficients are `Int`s, or `Rational{BigInt}`s if a fraction occurs. The number of
variables is one more than the largest index `i` of an `x[i]` (or `length(vars)`). From
GFPolyhedraArithmetic's `parse_rat` (RatParser.jl, BoT.jl), merged in consolidation step 4.
"""
function parse_latte_rat(text::AbstractString; vars = nothing)
    content = replace(text, r"\s+" => "")
    nvars = 0
    for m in eachmatch(r"x\[(\d+)\]", content)
        nvars = max(nvars, parse(Int, m.captures[1]) + 1)
    end
    vars === nothing || (nvars = max(nvars, length(vars)))
    vs = vars === nothing ? default_variables(nvars) : vars
    (isempty(content) || content == "0") && return RationalGeneratingFunction{Int}(RationalTerm{Int}[]; vars = vs)
    raw = Tuple{Vector{Vector{Int}},Vector{Rational{BigInt}},Vector{Vector{Int}}}[]
    for t in split_depth0(content, '+')
        isempty(t) && continue
        parts = split_depth0(t, '/')
        length(parts) <= 2 || error("expected NUM/DEN term, got: $t")
        numstr = strip_outer_parens(parts[1])
        nummonos = numstr == "1" ? [(one(Rational{BigInt}), zeros(Int, nvars))] :
                   [parse_signed_monomial(m, nvars) for m in split_depth0(numstr, '+') if !isempty(m)]
        denrays = Vector{Int}[]
        if length(parts) == 2
            denstr = strip_outer_parens(parts[2])
            for f in split_depth0(denstr, '*')
                f2 = strip_outer_parens(f)
                startswith(f2, "1-") || error("expected denominator factor (1-...), got: $f2")
                coef, exps = parse_signed_monomial(f2[3:end], nvars)
                coef == 1 || error("unexpected coefficient $coef in denominator factor: $f2")
                push!(denrays, exps)
            end
        end
        push!(raw, ([e for (_, e) in nummonos], [c for (c, _) in nummonos], denrays))
    end
    if all(r -> all(isinteger, r[2]), raw)
        return RationalGeneratingFunction{Int}([RationalTerm{Int}(r[1], Int.(r[2]), r[3]) for r in raw]; vars = vs)
    else
        return RationalGeneratingFunction{Rational{BigInt}}([RationalTerm{Rational{BigInt}}(r...) for r in raw]; vars = vs)
    end
end

"""
    read_latte_rat(path_or_io; vars = nothing) -> RationalGeneratingFunction

Read a LattE `.rat` file ([`parse_latte_rat`](@ref)). (GFPolyhedraArithmetic's name for it,
`parse_rat(path)`, is kept in its alias module `alcyon.Geometry.GFPolyhedraArithmetic`.)
"""
read_latte_rat(io::IO; kw...) = parse_latte_rat(read(io, String); kw...)
read_latte_rat(path::AbstractString; kw...) = parse_latte_rat(read(path, String); kw...)

# from src/Algebra/rational_functions.jl (concept-placement pass, 2026: the writer of the
# `.rat` syntax goes with its parser), consolidation step 4; the term printer `_term_str` is
# that of RationalGeneratingFunction's `show` (from GFPolyhedraArithmetic's
# BoT.jl, Betsani and Zafeirakis Zafeirakopoulos)
"""
    latte_string(f)

`f` in the syntax of LattE's `.rat` files (`x[0], x[1], …`; one term per line, `\\n + `
between terms; a coefficient c ≠ 1 is written `c*monomial`, negative ones as `(-c)*monomial`),
which [`read_latte_rat`](@ref) / [`parse_latte_rat`](@ref) parse back.
"""
latte_string(f::RationalGeneratingFunction) =
    iszero(f) ? "0" : join([Algebra._term_str(t, j -> "x[$(j-1)]") for t in f.terms], "\n + ")

"""
    write_latte_rat(path_or_io, f)

Write `f` in LattE's `.rat` syntax (`latte_string(f)`), which `read_latte_rat` reads back.
"""
write_latte_rat(io::IO, f::RationalGeneratingFunction) = (print(io, latte_string(f)); println(io); nothing)
write_latte_rat(path::AbstractString, f::RationalGeneratingFunction) = open(io -> write_latte_rat(io, f), path, "w")

"""
    load_rat_blackbox(path)

The black box `(; honest, nvars)` of the generating function in the LattE `.rat` file at
`path`: `load_rat_blackbox(read_latte_rat(path))` (the method for a RationalGeneratingFunction
is in alcyon.Algebra since the concept-placement pass). From GFPolyhedraArithmetic,
RatParser.jl.
"""
load_rat_blackbox(path::AbstractString) = load_rat_blackbox(read_latte_rat(path))

# --- H-representations ----------------------------------------------------------------------

"""
    read_latte_hrep(path) -> (nvars, rows, linearity, nonneg)

Parse a LattE H-representation file, in either LattE's native format (no extension, or
`.latte`) or cddlib's `.ine` format. A row `b a_1 ... a_n` encodes `b + a_1 x_1 + … + a_n x_n
≥ 0` (an equation for the rows listed in `linearity`); `nonnegative` adds `x_i ≥ 0`. Returns
the rows `[b, a_1, …, a_n]` and the Sets of 1-indexed `linearity` rows / `nonnegative`
variables. From GFPolyhedraArithmetic, deprecated/LatteExamples.jl.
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
    latte_polytope(path) -> Polytope

The polytope `{x : b + A x ≥ 0}` (with the equations and non-negativity constraints) of a
LattE H-representation file ([`read_latte_hrep`](@ref)), as an alcyon `Polytope`.
(consolidation step 4)
"""
function latte_polytope(path::AbstractString)
    n, rows, linearity, nonneg = read_latte_hrep(path)
    ineq = [r for (i, r) in enumerate(rows) if !(i in linearity)]
    for j in sort(collect(nonneg))
        push!(ineq, [k == j + 1 ? 1 : 0 for k in 1:n+1])
    end
    eqs = [r for (i, r) in enumerate(rows) if i in linearity]
    # b + a x ≥ 0  <=>  -a x ≤ b
    A = isempty(ineq) ? zeros(Int, 0, n) : reduce(vcat, [permutedims(-r[2:end]) for r in ineq])
    b = Int[r[1] for r in ineq]
    equations = isempty(eqs) ? nothing :
        (reduce(vcat, [permutedims(r[2:end]) for r in eqs]), Int[-r[1] for r in eqs])
    return Polytope(A, b; equations)
end
