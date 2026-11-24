# Integer-valued polynomials in the parameters: the exponents of symbolic polynomials. Part of
# alcyon.Arithmetic (included by src/Arithmetic/Arithmetic.jl, after symbolic.jl).
# Author: Zafeirakis Zafeirakopoulos (2026), following S. M. Watt's papers on symbolic
# polynomials (2006, 2008): an integer-valued polynomial has integer coefficients in the binomial
# basis Π C(n_i, j_i) (Ostrowski, Pólya, 1919), and its fixed divisor is the gcd of these
# coefficients.
#
# A polynomial in the parameters is a Dict monomial => coefficient, a monomial the sorted vector
# of `symbol => exponent` (the empty vector is the constant monomial).

using ..Citation: cite       # the papers implemented here, cited inside the functions


_pconst(c) = iszero(c) ? Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}() :
              Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}(Vector{Pair{Symbol,Int}}() => Rational{BigInt}(c))
_pvar(s::Symbol) = Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}([s => 1] => one(Rational{BigInt}))
function _padd(a::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}, b::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}, sb = 1)
    r = copy(a)
    for (m, c) in b
        v = get(r, m, zero(Rational{BigInt})) + sb * c
        iszero(v) ? delete!(r, m) : (r[m] = v)
    end
    return r
end
_pscale(a::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}, c) =
    iszero(c) ? Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}() : Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}(m => c * v for (m, v) in a)
function _mmul(a::Vector{Pair{Symbol,Int}}, b::Vector{Pair{Symbol,Int}})
    d = Dict{Symbol,Int}(a)
    for (s, k) in b
        d[s] = get(d, s, 0) + k
    end
    return sort!([s => k for (s, k) in d if k != 0]; by = first)
end
function _pmul(a::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}, b::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}})
    r = Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}()
    for (ma, ca) in a, (mb, cb) in b
        m = _mmul(ma, mb)
        v = get(r, m, zero(Rational{BigInt})) + ca * cb
        iszero(v) ? delete!(r, m) : (r[m] = v)
    end
    return r
end
function _ppow(a::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}, k::Integer)
    r = _pconst(1)
    for _ in 1:k
        r = _pmul(r, a)
    end
    return r
end
_pisconstant(a::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}) = all(isempty, keys(a))
_pconstant_value(a::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}) = get(a, Vector{Pair{Symbol,Int}}(), zero(Rational{BigInt}))
_pdegree(a::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}) = maximum((sum(last, m; init = 0) for m in keys(a)); init = 0)

# the polynomial form of an expression in the parameters: numbers, symbols, + - *, ^ by a
# non-negative integer, / and // by a non-zero constant; nothing for any other expression
_polyform(e) = nothing
_polyform(e::Union{Integer,Rational}) = _pconst(e)
_polyform(e::Symbol) = _pvar(e)
function _polyform(e::Expr)
    e.head isa Symbol && e.head !== :call && isempty(e.args) && return _pvar(e.head)  # Expr(:α)
    (e.head === :call && length(e.args) >= 2) || return nothing
    op = e.args[1]
    if op === :^ && length(e.args) == 3
        k = e.args[3]
        (k isa Integer && k >= 0) || return nothing
        b = _polyform(e.args[2])
        return b === nothing ? nothing : _ppow(b, k)
    end
    fs = [_polyform(a) for a in e.args[2:end]]
    any(isnothing, fs) && return nothing
    op === :+ && return reduce(_padd, fs; init = Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}())
    op === :- && length(fs) == 1 && return _pscale(fs[1], -1)
    op === :- && length(fs) == 2 && return _padd(fs[1], fs[2], -1)
    op === :* && return reduce(_pmul, fs; init = _pconst(1))
    if op in (:/, ://) && length(fs) == 2 && _pisconstant(fs[2]) && !iszero(_pconstant_value(fs[2]))
        return _pscale(fs[1], 1 // _pconstant_value(fs[2]))
    end
    return nothing
end

"""
    polynomial_form(e) -> Dict or nothing

The polynomial form of `e` (a `Symbolic` value, `Symbol`, `Expr` or number) in its symbols: a
Dict from monomials (sorted vectors of `symbol => exponent`; the empty vector for the constant)
to `Rational{BigInt}` coefficients, without zero coefficients; `nothing` when `e` is not a
polynomial (built from numbers, symbols, `+ - *`, `^` by a non-negative integer and `/`, `//`
by a non-zero constant). (2026, Zafeirakis Zafeirakopoulos)
"""
polynomial_form(e::AffineSymbolic) =
    _padd(_pconst(e.constant), Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}(Pair{Symbol,Int}[s => 1] => c for (s, c) in e.coefficients))
polynomial_form(e::Symbolic) = _polyform(e.val)
polynomial_form(e) = _polyform(e)

# the canonical expression of a polynomial form: terms by decreasing degree, then by monomial
function _polyform_expr(p::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}})
    isempty(p) && return 0
    ms = sort!(collect(keys(p)); by = m -> (-sum(last, m; init = 0), string(m)))
    terms = Any[]
    for m in ms
        c = p[m]
        factors = Any[k == 1 ? s : Expr(:call, :^, s, k) for (s, k) in m]
        if isempty(factors)
            push!(terms, _plain(c))
        else
            mono = length(factors) == 1 ? factors[1] : Expr(:call, :*, factors...)
            push!(terms, isone(c) ? mono : isone(-c) ? Expr(:call, :-, mono) : Expr(:call, :*, _plain(c), mono))
        end
    end
    return length(terms) == 1 ? terms[1] : Expr(:call, :+, terms...)
end

"""
    polynomial_simplify(v::Symbolic) -> Symbolic

`v` in the canonical form of a polynomial in its symbols when it is one (see
[`polynomial_form`](@ref)): an [`AffineSymbolic`](@ref) value when of degree at most 1, otherwise
a [`SymbolicExpression`](@ref) with the canonical expression (terms by decreasing degree), so
that equal polynomials are `==`. Other values are returned unchanged. (2026, Zafeirakis
Zafeirakopoulos)
"""
polynomial_simplify(v::AffineSymbolic) = v
function polynomial_simplify(v::SymbolicExpression{D}) where {D}
    isempty(v.bound) || return v
    p = _polyform(v.val)
    p === nothing && return v
    return _from_polyform(D, p)
end
function _from_polyform(::Type{D}, p::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}) where {D}
    if _pdegree(p) <= 1
        return AffineSymbolic{D}([m[1].first => c for (m, c) in p if !isempty(m)], _pconstant_value(p))
    end
    val = _polyform_expr(p)
    return SymbolicExpression{D}(val, symbols(val), Set{Symbol}())
end

# ---------------------------------------------------------------------------------------------
# The binomial basis Π C(n_i, j_i) and fixed divisors

# Stirling numbers of the second kind S(k, j), 0 ≤ j ≤ k
function _stirling2(k::Integer)
    S = zeros(BigInt, k + 1, k + 1)
    S[1, 1] = 1
    for n in 1:k, j in 1:n
        S[n+1, j+1] = j * S[n, j+1] + S[n, j]
    end
    return S
end

"""
    binomial_basis(e) -> Dict

The coefficients of the polynomial `e` (anything [`polynomial_form`](@ref) accepts) in the
binomial basis ``\\prod_i \\binom{n_i}{j_i}``: a Dict from the index vectors (sorted
`symbol => j_i`, the empty vector for 1) to `Rational{BigInt}` coefficients. By
``n^k = \\sum_j S(k, j)\\, j!\\, \\binom{n}{j}`` (Stirling numbers of the second kind). `e` is
integer-valued if and only if these coefficients are integers, and its fixed divisor is their
gcd; the change of basis of Watt's extension algorithms
[DBLP:conf/dagstuhl/Watt06a](@cite). (2026, Zafeirakis Zafeirakopoulos)
"""
function binomial_basis(e)
    cite("DBLP:conf/dagstuhl/Watt06a")   # integer-valued exponents in the binomial basis
    p = e isa Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}} ? e : polynomial_form(e)
    p === nothing && throw(ArgumentError("$e is not a polynomial in its symbols"))
    r = Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}()
    for (m, c) in p
        # Π_i n_i^{k_i} = Π_i Σ_j S(k_i, j) j! C(n_i, j)
        parts = [begin
                     S = _stirling2(k)
                     [(j, S[k+1, j+1] * factorial(big(j))) for j in 1:k if !iszero(S[k+1, j+1])]
                 end for (_, k) in m]
        syms = first.(m)
        for choice in Iterators.product(parts...)
            key = sort!([syms[i] => choice[i][1] for i in eachindex(syms)]; by = first)
            v = get(r, key, zero(Rational{BigInt})) + c * prod((x[2] for x in choice); init = big(1))
            iszero(v) ? delete!(r, key) : (r[key] = v)
        end
    end
    return r
end

"""
    from_binomial_basis(b::Dict) -> Dict

The polynomial form (power basis) of the coefficients `b` in the binomial basis, the inverse of
[`binomial_basis`](@ref).
"""
function from_binomial_basis(b::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}})
    r = Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}()
    for (m, c) in b
        term = _pconst(c)
        for (s, j) in m
            # C(n, j) = n (n - 1) ⋯ (n - j + 1) / j!
            f = _pconst(1 // factorial(big(j)))
            for i in 0:j-1
                f = _pmul(f, _padd(_pvar(s), _pconst(-i)))
            end
            term = _pmul(term, f)
        end
        r = _padd(r, term)
    end
    return r
end

"""
    is_integer_valued(e) -> Bool

Whether the polynomial `e` in its symbols takes integer values at all integer points: its
coefficients in the binomial basis are integers (Ostrowski, Pólya, 1919; used by Watt
[DBLP:conf/dagstuhl/Watt06a](@cite)). E.g. `n(n - 1)/2` is, `n/2` is not.
"""
is_integer_valued(e) = all(isinteger, values(binomial_basis(e)))

"""
    fixed_divisor(e) -> BigInt

The fixed divisor of the integer-valued polynomial `e`: the largest integer dividing all its
values at integer points, the gcd of its coefficients in the binomial basis (Watt
[DBLP:conf/dagstuhl/Watt06a](@cite)); e.g. 2 for `n^2 + n`.
"""
function fixed_divisor(e)
    cite("DBLP:conf/dagstuhl/Watt06a")   # fixed divisors as the content in the binomial basis
    b = binomial_basis(e)
    all(isinteger, values(b)) || throw(ArgumentError("$e is not integer-valued"))
    return reduce(gcd, (numerator(c) for c in values(b)); init = big(0))
end
