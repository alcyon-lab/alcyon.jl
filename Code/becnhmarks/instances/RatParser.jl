using Nemo

# Parser + evaluator for LattE's `.rat` files (from `latte-count
# --multivariate-generating-function`): a polytope's lattice-point
# generating function, given as an UNSIMPLIFIED sum of rational functions
# (one per vertex tangent-cone triangulation piece):
#     sum_k  ( sum_i c_{k,i} x^{num_ki} )  /  ( prod_j (1 - x^{den_kj}) )
# We parse this into plain numeric data (coefficients + exponent vectors)
# rather than building and JIT-compiling a Julia expression from the source
# text -- for instances with thousands of monomials the latter is far too
# slow to compile, whereas evaluating the parsed data is a handful of
# numeric loops, exactly as cheap as the hand-written blackboxes it
# replaces.
#
# With LattE's default Barvinok decomposition into unimodular cones (i.e.
# *without* `--no-decomposition`), each cone contributes a signed term, and
# LattE pre-combines repeated same-sign monomials within a numerator into a
# single `(-N)*monomial` atom rather than N separate `-monomial` summands --
# a bare monomial (no numeric prefix) still means coefficient +1, as with
# `--no-decomposition` output, where every coefficient is 1.

struct RatTerm
    num::Vector{Tuple{Int,Vector{Int}}}   # numerator monomials: (coefficient, exponent vector)
    den::Vector{Vector{Int}}              # denominator factors (1 - x^ray), ray exponent vectors
end

struct RatFunction
    nvars::Int
    terms::Vector{RatTerm}
end

# Split `s` on single-char `sep`, only where parenthesis depth is 0.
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

const ATOM_RE = r"^x\[(\d+)\](?:\^\(?(-?\d+)\)?)?$"
const COEF_RE = r"^\(?(-?\d+)\)?$"

"""
    parse_monomial(s, nvars) -> (coef, exponents)

Parse a `*`-separated numerator summand into its integer coefficient
(1 if no numeric atom is present) and its exponent vector.
"""
function parse_monomial(s::AbstractString, nvars::Int)
    e = zeros(Int, nvars)
    coef = 1
    s == "1" && return (coef, e)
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
        coef *= parse(Int, cm.captures[1])
    end
    return (coef, e)
end

function parse_rat(path::AbstractString)
    content = replace(read(path, String), r"\s+" => "")
    nvars = 0
    for m in eachmatch(r"x\[(\d+)\]", content)
        nvars = max(nvars, parse(Int, m.captures[1]) + 1)
    end
    terms = RatTerm[]
    for t in split_depth0(content, '+')
        parts = split_depth0(t, '/')
        length(parts) == 2 || error("expected NUM/DEN term, got: $t")
        numstr, denstr = parts
        numstr = strip_outer_parens(numstr)
        nummonos = numstr == "1" ? [(1, zeros(Int, nvars))] :
                   [parse_monomial(m, nvars) for m in split_depth0(numstr, '+')]
        denstr = strip_outer_parens(denstr)
        denrays = Vector{Int}[]
        for f in split_depth0(denstr, '*')
            f2 = strip_outer_parens(f)
            startswith(f2, "1-") || error("expected denominator factor (1-...), got: $f2")
            coef, exps = parse_monomial(f2[3:end], nvars)
            coef == 1 || error("unexpected coefficient $coef in denominator factor: $f2")
            push!(denrays, exps)
        end
        push!(terms, RatTerm(nummonos, denrays))
    end
    return RatFunction(nvars, terms)
end

function monomial_str(c::Int, e::Vector{Int})
    atoms = String[]
    for j in eachindex(e)
        e[j] == 0 && continue
        push!(atoms, e[j] == 1 ? "x[$(j-1)]" : "x[$(j-1)]^($(e[j]))")
    end
    sign = c < 0 ? "-" : ""
    ac = abs(c)
    isempty(atoms) && return sign * string(ac)
    coef = ac == 1 ? "" : "$ac*"
    return sign * coef * join(atoms, "*")
end

function join_signed(strs::AbstractVector{<:AbstractString})
    isempty(strs) && return "0"
    out = strs[1]
    for s in strs[2:end]
        out *= startswith(s, "-") ? " - " * s[2:end] : " + " * s
    end
    return out
end

function Base.show(io::IO, term::RatTerm)
    numstr = join_signed([monomial_str(c, e) for (c, e) in term.num])
    denstr = join(["(1-" * monomial_str(1, b) * ")" for b in term.den], "*")
    print(io, isempty(term.den) ? numstr : "($numstr)/($denstr)")
end

function Base.show(io::IO, rf::RatFunction)
    print(io, join(sprint.(show, rf.terms), " + "))
end

function evaluate(rf::RatFunction, pt::AbstractVector)
    total = zero(pt[1])
    for term in rf.terms
        numval = sum(c * prod(pt[j]^e[j] for j in 1:rf.nvars) for (c, e) in term.num)
        denval = prod(1 - prod(pt[j]^e[j] for j in 1:rf.nvars) for e in term.den)
        total += numval // denval
    end
    return total
end

"""
    load_rat_blackbox(path)

Returns `(; honest, nvars)` where `honest(pt)` evaluates the polytope's
generating function (as parsed from the `.rat` file at `path`) at `pt`
(a Vector of Nemo.QQ-convertible values), using exact rational arithmetic.
"""
function load_rat_blackbox(path::AbstractString)
    rf = parse_rat(path)
    honest(pt) = evaluate(rf, Nemo.QQ.(pt))
    return (; honest, nvars=rf.nvars)
end
