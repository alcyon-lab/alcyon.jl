# Sparse polynomials of the family Polynomial{C,E,V}: a list of terms (coefficient, exponent
# vector), for the exponents that Nemo cannot hold (symbolic exponents Symbolic{ZZ}, negative
# exponents ZZ: Laurent polynomials) and coefficients such as Symbolic{QQ}. Part of
# alcyon.Algebra.Polynomials.
# Author: Zafeirakis Zafeirakopoulos (2026).
#
# The type is generic in its exponent and coefficient types; the symbolic values Symbolic{D} are
# defined in alcyon.Arithmetic, which is loaded after this module, and add their methods to the
# hooks `_canonical_exponent`, `_numeric`, `_iszero_coefficient` (src/Arithmetic/symbolic.jl)
# and to `substitute` (parameters in the coefficients and the exponents).

# the Julia type of the elements of a domain tag (QQ -> Rational{BigInt}, ZZ and NN -> Int for
# exponents, BigInt for coefficients; a Symbolic{D} or a Julia type is its own)
_coefficient_type(::Type{T}) where {T} = T
_coefficient_type(::Type{_Algebra.QQ}) = Rational{BigInt}
_coefficient_type(::Type{_Algebra.ZZ}) = BigInt
_exponent_type(::Type{T}) where {T} = T
_exponent_type(::Type{_Algebra.NN}) = Int
_exponent_type(::Type{_Algebra.ZZ}) = Int

# hooks, extended by alcyon.Arithmetic for the symbolic values: the canonical form of an exponent
# (equal exponents must be ==), the number a value stands for (an error if it has symbols), and
# whether a coefficient is zero
_canonical_exponent(x) = x
_numeric(x::Number) = x
_numeric(x) = throw(ArgumentError("$x is not a number (substitute its symbols first)"))
_iszero_coefficient(c) = c == 0

"""
    SparsePolynomial{C,E,V}(vars, terms)

A polynomial of the family [`Polynomial`](@ref)`{C,E,V}` as a list of terms: `vars` the
variables (`Symbol`s; one for `V = Univariate`), `terms` a collection of `coefficient =>
exponents` (an exponent vector, one entry per variable). The coefficients are elements of `C`
(`Rational{BigInt}` for `QQ`, `BigInt` for `ZZ`, `Symbolic{QQ}` values, ...), the exponents of
`E` (`Int` for `NN` and `ZZ`, `Symbolic{ZZ}` values for symbolic exponents). Terms with equal
exponents are added (symbolic exponents in their affine normal form), zero terms dropped, the
variables sorted.

For the exponents that Nemo cannot hold: `E = Symbolic{ZZ}` (e.g. ``x^n``, ``x^{2t-1} y^s``) or
`E = ZZ` (Laurent polynomials); with exponents in `NN`, [`UnivariatePolynomial`](@ref) and
[`MultivariatePolynomial`](@ref) are the efficient types, and the conversions
`UnivariatePolynomial(p)`, `MultivariatePolynomial(p)`, `SparsePolynomial{C,E,V}(q)` go both
ways (for numeric exponents). Arithmetic: `+`, `-`, `*`, `^` (an integer power; a symbolic
power of a monomial with coefficient 1), with numbers. `p(x...)` evaluates at numbers (the
exponents and coefficients must be numeric: substitute the parameters first, `substitute` of
`alcyon.Arithmetic`). Quotients are [`RationalFunction`](@ref)s: `p // q`.

# Examples
```julia
using alcyon
using alcyon.Algebra: QQ, NN, ZZ
using alcyon.Arithmetic: Symbolic, substitute
using alcyon.Algebra.Polynomials: sparse_polyvar
x = sparse_polyvar(:x; exponents = Symbolic{ZZ})   # a SparsePolynomial{QQ,Symbolic{ZZ},Univariate}
p = x^Symbolic{ZZ}(:n) - 1                          # x^n - 1
q = substitute(p, :n => 3)                          # x^3 - 1, exponents still of type Symbolic{ZZ}
UnivariatePolynomial(q)                             # x^3 - 1, a UnivariatePolynomial{Nemo.QQPolyRingElem,QQ}
```
"""
struct SparsePolynomial{C,E,V,T,X} <: Polynomial{C,E,V}
    vars::Vector{Symbol}
    terms::Vector{Pair{T,Vector{X}}}

    function SparsePolynomial{C,E,V}(vars::AbstractVector{Symbol}, terms) where {C,E,V}
        V in (Univariate, Multivariate) ||
            throw(ArgumentError("the variables kind V must be Univariate or Multivariate, not $V"))
        V === Univariate && length(vars) != 1 &&
            throw(ArgumentError("a univariate polynomial has one variable, not $(length(vars))"))
        allunique(vars) || throw(ArgumentError("repeated variables in $vars"))
        T, X = _coefficient_type(C), _exponent_type(E)
        perm = sortperm(vars)
        merged = Dict{Vector{X},T}()
        order = Vector{X}[]
        for (c, e) in terms
            length(e) == length(vars) ||
                throw(DimensionMismatch("an exponent vector of length $(length(e)) for $(length(vars)) variables"))
            ex = X[_canonical_exponent(convert(X, e[i])) for i in perm]
            E === _Algebra.NN && any(k -> k isa Number && k < 0, ex) &&
                throw(ArgumentError("negative exponent $ex in a polynomial with exponents in NN"))
            if haskey(merged, ex)
                merged[ex] += convert(T, c)
            else
                merged[ex] = convert(T, c)
                push!(order, ex)
            end
        end
        kept = Pair{T,Vector{X}}[merged[ex] => ex for ex in order if !_iszero_coefficient(merged[ex])]
        return new{C,E,V,T,X}(collect(Symbol, vars[perm]), kept)
    end
end

"""
    sparse_polyvar(v::Symbol; coefficients = QQ, exponents = NN) -> SparsePolynomial

The variable `v` as a univariate [`SparsePolynomial`](@ref)`{coefficients,exponents,Univariate}`,
e.g. `sparse_polyvar(:x; exponents = Symbolic{ZZ})` for symbolic exponents, `exponents = ZZ` for
Laurent polynomials.
"""
function sparse_polyvar(v::Symbol; coefficients = _Algebra.QQ, exponents = _Algebra.NN)
    T, X = _coefficient_type(coefficients), _exponent_type(exponents)
    return SparsePolynomial{coefficients,exponents,Univariate}([v], [one(T) => X[one(X)]])
end

"""
    terms(p::SparsePolynomial) -> Vector{Pair}

The terms `coefficient => exponents` of `p` (exponent vectors in the order of `vars(p)`).
"""
terms(p::SparsePolynomial) = p.terms
vars(p::SparsePolynomial) = copy(p.vars)
Base.broadcastable(p::SparsePolynomial) = Ref(p)

_sparse_kind(vars, V1, V2) = V1 === Univariate && V2 === Univariate && length(vars) == 1 ? Univariate : Multivariate

# the terms of p with exponent vectors over `vars` (a superset of p.vars)
function _embed(p::SparsePolynomial{C,E,V,T,X}, vars) where {C,E,V,T,X}
    idx = [findfirst(==(v), p.vars) for v in vars]
    return [c => X[i === nothing ? zero(X) : e[i] for i in idx] for (c, e) in p.terms]
end

function _combine(a::SparsePolynomial{C,E,V1}, b::SparsePolynomial{C,E,V2}, tb) where {C,E,V1,V2}
    vars = sort!(union(a.vars, b.vars))
    return SparsePolynomial{C,E,_sparse_kind(vars, V1, V2)}(vars, vcat(_embed(a, vars), tb(_embed(b, vars))))
end
Base.:+(a::SparsePolynomial{C,E}, b::SparsePolynomial{C,E}) where {C,E} = _combine(a, b, identity)
Base.:-(a::SparsePolynomial{C,E}, b::SparsePolynomial{C,E}) where {C,E} =
    _combine(a, b, ts -> [-c => e for (c, e) in ts])
Base.:-(a::SparsePolynomial{C,E,V}) where {C,E,V} = SparsePolynomial{C,E,V}(a.vars, [-c => e for (c, e) in a.terms])

function Base.:*(a::SparsePolynomial{C,E,V1}, b::SparsePolynomial{C,E,V2}) where {C,E,V1,V2}
    vars = sort!(union(a.vars, b.vars))
    ta, tb = _embed(a, vars), _embed(b, vars)
    return SparsePolynomial{C,E,_sparse_kind(vars, V1, V2)}(vars,
        [ca * cb => ea .+ eb for (ca, ea) in ta for (cb, eb) in tb])
end

# with scalars (coefficients of the domain)
_constant_like(p::SparsePolynomial{C,E,V,T,X}, c) where {C,E,V,T,X} =
    SparsePolynomial{C,E,V}(p.vars, [convert(T, c) => zeros(X, length(p.vars))])
Base.:+(a::SparsePolynomial, c::Number) = a + _constant_like(a, c)
Base.:+(c::Number, a::SparsePolynomial) = a + c
Base.:-(a::SparsePolynomial, c::Number) = a + (-c)
Base.:-(c::Number, a::SparsePolynomial) = -a + c
Base.:*(a::SparsePolynomial{C,E,V}, c::Number) where {C,E,V} = SparsePolynomial{C,E,V}(a.vars, [k * c => e for (k, e) in a.terms])
Base.:*(c::Number, a::SparsePolynomial) = a * c

function Base.:^(a::SparsePolynomial, n::Integer)
    n >= 0 || return inv(a)^(-n)
    r = one(a)
    for _ in 1:n
        r *= a
    end
    return r
end
# the inverse of a monomial, when the exponents may be negative (E = ZZ: Laurent polynomials,
# or symbolic exponents); otherwise the inverse is a RationalFunction, one(p) // p
function Base.inv(a::SparsePolynomial{C,E,V,T,X}) where {C,E,V,T,X}
    E === _Algebra.NN &&
        throw(DomainError(a, "a polynomial with exponents in NN has no polynomial inverse: use the RationalFunction one(p) // p"))
    length(a.terms) == 1 ||
        throw(DomainError(a, "only a monomial has a polynomial inverse: use the RationalFunction one(p) // p"))
    c, e = a.terms[1]
    return SparsePolynomial{C,E,V}(a.vars, [inv(c) => X[-k for k in e]])
end

# a power with a non-integer (e.g. symbolic) exponent: only of a monomial with coefficient 1
function Base.:^(a::SparsePolynomial{C,E,V,T,X}, n) where {C,E,V,T,X}
    length(a.terms) == 1 && _isone_number(a.terms[1].first) ||
        throw(ArgumentError("only a monomial with coefficient 1 has a symbolic power"))
    c, e = a.terms[1]
    return SparsePolynomial{C,E,V}(a.vars, [c => X[_canonical_exponent(k * n) for k in e]])
end
_numeric_or_nothing(c) = try _numeric(c) catch; nothing end
_isone_number(c) = (n = _numeric_or_nothing(c); n !== nothing && isone(n))

Base.zero(a::SparsePolynomial{C,E,V}) where {C,E,V} = SparsePolynomial{C,E,V}(a.vars, Pair[])
Base.one(a::SparsePolynomial{C,E,V,T}) where {C,E,V,T} = _constant_like(a, one(T))
Base.iszero(a::SparsePolynomial) = isempty(a.terms)

# equality: the same terms, the variables that occur aligned (canonical forms are compared)
function Base.:(==)(a::SparsePolynomial{C,E}, b::SparsePolynomial{C,E}) where {C,E}
    vars = sort!(union(a.vars, b.vars))
    return Set(_embed(a, vars)) == Set(_embed(b, vars))
end
Base.:(==)(a::SparsePolynomial, c::Number) = a == _constant_like(a, c)
Base.:(==)(c::Number, a::SparsePolynomial) = a == c
# (independent of variables that do not occur, as ==)
Base.hash(a::SparsePolynomial, h::UInt) =
    hash(Set((c, Dict(v => k for (v, k) in zip(a.vars, e) if !_is_zero_exponent(k))) for (c, e) in a.terms),
         hash(:SparsePolynomial, h))

# whether some exponent or coefficient of `p` still holds symbols (`issymbolic(p)` of
# alcyon.Arithmetic)
function _has_symbols(p::SparsePolynomial)
    any(t -> _numeric_or_nothing(t.first) === nothing || any(k -> _numeric_or_nothing(k) === nothing, t.second), p.terms)
end

# evaluation at numbers (numeric exponents and coefficients)
function (p::SparsePolynomial)(xs...)
    length(xs) == length(p.vars) ||
        throw(ArgumentError("$(length(p.vars)) values needed, for the variables $(p.vars)"))
    return sum((_numeric(c) * prod((x^_numeric(k) for (x, k) in zip(xs, e)); init = 1) for (c, e) in p.terms);
               init = 0)
end

function Base.show(io::IO, p::SparsePolynomial)
    isempty(p.terms) && return print(io, "0")
    out = ""
    for (n, (c, e)) in enumerate(p.terms)
        t = _show_term(c, [_show_factor(v, k) for (v, k) in zip(p.vars, e) if !_is_zero_exponent(k)])
        out = n == 1 ? t : startswith(t, "-") ? out * " - " * t[2:end] : out * " + " * t
    end
    print(io, out)
end
_is_zero_exponent(k) = (n = _numeric_or_nothing(k); n !== nothing && iszero(n))
# x, x^3, x^n, x^(2t - 1)
function _show_factor(v, k)
    n = _numeric_or_nothing(k)
    n !== nothing && return isone(n) ? string(v) : string(v, "^", _show_number(n))
    s = _show_exponent(k)
    return occursin(r"^[A-Za-z_][A-Za-z_0-9]*$", s) ? string(v, "^", s) : string(v, "^(", s, ")")
end
_show_number(n::Rational) = isinteger(n) ? string(numerator(n)) : string(numerator(n), "/", denominator(n))
_show_number(n) = string(n)
function _show_term(c, factors)
    mono = join(factors, "*")
    n = _numeric_or_nothing(c)
    if n === nothing
        cs = "(" * _show_exponent(c) * ")"
        return isempty(mono) ? cs : cs * "*" * mono
    end
    isempty(mono) && return _show_number(n)
    isone(n) && return mono
    isone(-n) && return "-" * mono
    return _show_number(n) * "*" * mono
end
_show_exponent(k) = string(k)

# ---------------------------------------------------------------------------------------------
# conversions to and from the Nemo-backed polynomials (exponents in NN)

"""
    SparsePolynomial{C,E,V}(q::UnivariatePolynomial)
    SparsePolynomial{C,E,V}(q::MultivariatePolynomial)

The terms of a Nemo-backed polynomial as a [`SparsePolynomial`](@ref) with coefficient domain
`C` and exponent domain `E` (e.g. `Symbolic{ZZ}`, to raise them to symbolic powers).
"""
SparsePolynomial{C,E,V}(q::UnivariatePolynomial) where {C,E,V} =
    SparsePolynomial{C,E,V}([var(q)], [c => [k - 1] for (k, c) in enumerate(coefficients(q)) if !iszero(c)])
function SparsePolynomial{C,E,V}(q::MultivariatePolynomial) where {C,E,V}
    sv = AA.symbols(parent(q.p))
    return SparsePolynomial{C,E,V}(collect(Symbol, sv),
        [_tojulia(c) => collect(Int, e) for (c, e) in zip(AA.coefficients(q.p), AA.exponent_vectors(q.p))])
end

# the Nemo base ring of a coefficient domain
_nemo_ring(::Type{_Algebra.QQ}) = Nemo.QQ
_nemo_ring(::Type{_Algebra.ZZ}) = Nemo.ZZ
_nemo_ring(::Type{T}) where {T} = Nemo.QQ

"""
    UnivariatePolynomial(p::SparsePolynomial)
    MultivariatePolynomial(p::SparsePolynomial)

`p` as a Nemo-backed polynomial: its exponents must be non-negative integers and its
coefficients numbers (substitute the parameters first).
"""
function MultivariatePolynomial(p::SparsePolynomial{C}) where {C}
    K = _nemo_ring(C)
    r = MultivariatePolynomial(0; base = K)
    xs = [polyvar(v; base = K) for v in p.vars]
    for (c, e) in p.terms
        ks = [_nonnegative_exponent(k) for k in e]
        r += _numeric(c) * prod((x^k for (x, k) in zip(xs, ks)); init = MultivariatePolynomial(1; base = K))
    end
    return r
end
function UnivariatePolynomial(p::SparsePolynomial{C}) where {C}
    length(p.vars) <= 1 || throw(ArgumentError("a polynomial in $(p.vars) is not univariate"))
    return isempty(p.vars) ? UnivariatePolynomial(0; base = _nemo_ring(C)) : univariate(MultivariatePolynomial(p), p.vars[1])
end
function _nonnegative_exponent(k)
    n = _numeric(k)
    (isinteger(n) && n >= 0) || throw(ArgumentError("the exponent $n is not a non-negative integer"))
    return Int(n)
end
