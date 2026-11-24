# Rational functions of the family Polynomial{C,E,V}: quotients of two polynomials of the same
# coefficient domain, exponent domain and variables kind. Part of alcyon.Algebra.Polynomials.
# Author: Zafeirakis Zafeirakopoulos (2026).
#
# (The rational generating functions of alcyon.Algebra, sums of c x^a / Π (1 - x^b), are a
# different representation: src/Algebra/rational_functions.jl.)
# The simplification with symbolic exponents is the extension algorithm for the GCD of symbolic
# polynomials of S. M. Watt, "Two Families of Algorithms for Symbolic Polynomials" (2006),
# restricted to exponents affine in the parameters.

using ...Citation: cite      # the papers implemented here, cited inside the functions

"""
    RationalFunction{C,E,V}

The rational functions `num / den` with numerator and denominator in the family
[`Polynomial`](@ref)`{C,E,V}`: coefficients in `C`, exponents in `E`, variables `V`
(`Univariate` or `Multivariate`); e.g. `RationalFunction{QQ,NN,Univariate}`,
`RationalFunction{QQ,Symbolic{ZZ},Multivariate}` (symbolic exponents). Concrete types carry the
polynomial types of the numerator and the denominator as further parameters.

    RationalFunction(num, den)
    num // den

`numerator(r)`, `denominator(r)`; arithmetic `+ - * /` with rational functions, polynomials of
the family and numbers; `r == s` compares `num(r) den(s)` with `num(s) den(r)`; `r(x...)`
evaluates (exactly at rationals). `simplify(r)` divides out the gcd of numerator and
denominator (Nemo-backed polynomials, exponents in `NN`); quotients are not reduced
automatically. Mixing a univariate and a multivariate polynomial gives a `Multivariate`
rational function. With symbolic parameters, `substitute` (alcyon.Arithmetic) substitutes in
both.

# Examples
```julia
using alcyon
using alcyon.Algebra.Polynomials: UnivariatePolynomial, RationalFunction, simplify
x = UnivariatePolynomial([0, 1])          # x
r = (x^2 - 1) // (x - 1)                  # a RationalFunction{QQ,NN,Univariate}
simplify(r)                               # (x + 1) // 1
r(3)                                      # 4//1
```
"""
struct RationalFunction{C,E,V,N<:Polynomial{C,E,V},D<:Polynomial{C,E,V}}
    num::N
    den::D
    function RationalFunction(num::N, den::D, ::Val{:checked}) where {C,E,V,N<:Polynomial{C,E,V},D<:Polynomial{C,E,V}}
        iszero(den) && throw(DivideError())
        return new{C,E,V,N,D}(num, den)
    end
end

# The quotient of two polynomials of the family with the same coefficient and exponent domains.
# A univariate and a multivariate polynomial, or two univariate polynomials in different
# variables, give a Multivariate rational function (both made multivariate).
function RationalFunction(num::Polynomial{C,E}, den::Polynomial{C,E}) where {C,E}
    if variables_kind(num) === variables_kind(den) && !_different_variables(num, den)
        return RationalFunction(num, den, Val(:checked))
    end
    return RationalFunction(_multivariate_member(num), _multivariate_member(den), Val(:checked))
end
_multivariate_member(p::UnivariatePolynomial) = multivariate(p)
_multivariate_member(p::MultivariatePolynomial) = p
_multivariate_member(p::SparsePolynomial{C,E,Univariate}) where {C,E} =
    SparsePolynomial{C,E,Multivariate}(p.vars, p.terms)
_multivariate_member(p::SparsePolynomial{C,E,Multivariate}) where {C,E} = p
# two univariate polynomials in different variables (a constant has no variable)
_different_variables(a, b) = false
function _different_variables(a::Polynomial{C,E,Univariate}, b::Polynomial{C,E,Univariate}) where {C,E}
    va, vb = _univariate_var(a), _univariate_var(b)
    return va !== nothing && vb !== nothing && va != vb
end
_univariate_var(p::UnivariatePolynomial) = degree(p) > 0 ? var(p) : nothing
_univariate_var(p::SparsePolynomial) = all(t -> all(k -> k isa Number && iszero(k), t.second), p.terms) ? nothing : p.vars[1]

Base.://(num::Polynomial, den::Polynomial) = RationalFunction(num, den)
Base.://(c::Number, den::Polynomial) = (one(den) * c) // den
# (a polynomial // a number scales the polynomial, as for the Nemo-backed polynomials)
Base.://(a::SparsePolynomial, c::Number) = a * (1 // c)

Base.numerator(r::RationalFunction) = r.num
Base.denominator(r::RationalFunction) = r.den
coefficient_domain(::RationalFunction{C,E,V}) where {C,E,V} = C
exponent_domain(::RationalFunction{C,E,V}) where {C,E,V} = E
variables_kind(::RationalFunction{C,E,V}) where {C,E,V} = V
Base.broadcastable(r::RationalFunction) = Ref(r)

Base.:+(a::RationalFunction, b::RationalFunction) = (a.num * b.den + b.num * a.den) // (a.den * b.den)
Base.:-(a::RationalFunction, b::RationalFunction) = (a.num * b.den - b.num * a.den) // (a.den * b.den)
Base.:*(a::RationalFunction, b::RationalFunction) = (a.num * b.num) // (a.den * b.den)
Base.:/(a::RationalFunction, b::RationalFunction) = (a.num * b.den) // (a.den * b.num)
Base.://(a::RationalFunction, b::RationalFunction) = a / b
Base.:-(a::RationalFunction) = (-a.num) // a.den
Base.inv(a::RationalFunction) = a.den // a.num
function Base.:^(a::RationalFunction, n::Integer)
    n >= 0 ? (a.num^n) // (a.den^n) : (a.den^(-n)) // (a.num^(-n))
end

# with polynomials of the family and numbers
_as_fraction(p::Polynomial) = p // one(p)
_as_fraction(r::RationalFunction) = r
for op in (:+, :-, :*, :/)
    @eval begin
        Base.$op(a::RationalFunction, p::Polynomial) = $op(a, _as_fraction(p))
        Base.$op(p::Polynomial, a::RationalFunction) = $op(_as_fraction(p), a)
        Base.$op(a::RationalFunction, c::Number) = $op(a, _as_fraction(one(a.den) * c))
        Base.$op(c::Number, a::RationalFunction) = $op(_as_fraction(one(a.den) * c), a)
    end
end

Base.:(==)(a::RationalFunction, b::RationalFunction) = a.num * b.den == b.num * a.den
Base.:(==)(a::RationalFunction, p::Polynomial) = a.num == p * a.den
Base.:(==)(p::Polynomial, a::RationalFunction) = a == p
Base.:(==)(a::RationalFunction, c::Number) = a.num == a.den * c
Base.:(==)(c::Number, a::RationalFunction) = a == c
Base.iszero(a::RationalFunction) = iszero(a.num)
Base.zero(a::RationalFunction) = zero(a.num) // one(a.den)
Base.one(a::RationalFunction) = one(a.num) // one(a.den)

# evaluation: the quotient of the values (exact at rationals); univariate at a value, in general
# at `:variable => value` pairs
(r::RationalFunction{C,E,Univariate})(x) where {C,E} = _quotient(_value(r.num, x), _value(r.den, x))
(r::RationalFunction)(prs::Pair{Symbol}...) = _quotient(_value(r.num, prs), _value(r.den, prs))
function _quotient(n, d)
    iszero(d) && throw(DivideError())
    return _exact_quotient(n, d)
end
_value(p::UnivariatePolynomial, x) = p(x)
_value(p::SparsePolynomial, x) = p(x)
_value(p::UnivariatePolynomial, prs::Tuple) = degree(p) <= 0 ? constant_value(p) : evaluate(p, _pair_for(var(p), prs))
function _value(p::MultivariatePolynomial, prs::Tuple)
    foreach(v -> _pair_for(v, prs), vars(p))     # a value for every variable that occurs
    return evaluate(p, prs...)
end
_value(p::SparsePolynomial, prs::Tuple) = p((last(_pair_for(v, prs)) for v in p.vars)...)
function _pair_for(v::Symbol, prs)
    i = findfirst(pr -> first(pr) === v, prs)
    i === nothing && throw(ArgumentError("no value for the variable $v"))
    return prs[i]
end
_exact_quotient(a::Union{Integer,Rational}, b::Union{Integer,Rational}) = a // b
_exact_quotient(a, b) = a / b

"""
    simplify(r::RationalFunction) -> RationalFunction

`r` with the gcd of its numerator and denominator divided out.

* Nemo-backed polynomials (exponents in `NN`): the gcd of Nemo.
* Sparse polynomials (exponents in `ZZ`, symbolic exponents in `Symbolic{ZZ}`): every exponent
  is written as an affine form ``c_0 + \\sum_i c_i t_i`` in its parameters ``t_i`` (integer
  coefficients), and each power ``v^{t_i}`` of a variable becomes a new variable, so that
  ``x^{2n+3} = (x^n)^2 x^3``; the numerator and the denominator, multiplied by the same monomial
  to make all exponents non-negative, are then ordinary polynomials, whose gcd (Nemo) is divided
  out before the powers are put back. A factor found this way cancels for every value of the
  parameters: ``(x^{n+2} - x^n)/(x^2 - 1) = x^n``, ``(x^{2n} - 1)/(x^n - 1) = x^n + 1``,
  ``(x^{2n} - y^{2n})/(x^n - y^n) = x^n + y^n``. This is the extension algorithm for the GCD of
  symbolic polynomials [DBLP:conf/dagstuhl/Watt06a](@cite) for exponents affine in the
  parameters (power basis; Watt's algorithm also handles integer-valued polynomial exponents,
  through the binomial basis); the result is Watt's maximal uniform gcd, the largest common
  factor valid under every evaluation of the parameters. Cancellations that hold only for some values,
  or whose result has a symbolic number of terms, such as
  ``(x^n - y^n)/(x - y) = \\sum_{k=0}^{n-1} x^k y^{n-1-k}``, are not found: `r` is returned
  unchanged. So is `r` when an exponent is not affine with integer coefficients, or a
  coefficient is symbolic.
"""
function simplify(r::RationalFunction{C,E,V,N,D}) where {C,E,V,N<:Union{UnivariatePolynomial,MultivariatePolynomial},
                                                          D<:Union{UnivariatePolynomial,MultivariatePolynomial}}
    g = gcd(r.num, r.den)
    num, den = divide_exact(r.num, g), divide_exact(r.den, g)
    return num // den
end

# the sparse case: lift the symbolic powers to new variables (see the docstring)
_to_sparse(p::SparsePolynomial) = p
_to_sparse(p::UnivariatePolynomial) = SparsePolynomial{coefficient_domain(p),_Algebra.NN,Univariate}(p)
_to_sparse(p::MultivariatePolynomial) = SparsePolynomial{coefficient_domain(p),_Algebra.NN,Multivariate}(p)

# hooks: an exponent as (c0, Dict(parameter => coefficient)) with integers, or nothing; and back
# (alcyon.Arithmetic adds the methods for the symbolic exponents)
_exponent_parts(k::Integer) = (Int(k), Dict{Symbol,Int}())
_exponent_parts(k) = nothing
_exponent_from_parts(::Type{X}, c0::Integer, d::Dict) where {X<:Integer} =
    isempty(d) ? X(c0) : throw(ArgumentError("a symbolic exponent for the exponent type $X"))

function simplify(r::RationalFunction{C,E,V}) where {C,E,V}
    cite("DBLP:conf/dagstuhl/Watt06a")   # the extension algorithm for the GCD of symbolic polynomials
    num, den = _to_sparse(r.num), _to_sparse(r.den)
    vars = sort!(union(num.vars, den.vars))
    lifted = _lift_terms.((_embed(num, vars), _embed(den, vars)))
    any(isnothing, lifted) && return r
    (ln, ld) = lifted
    # the new variables: one per (variable, parameter)
    keys_ = sort!(unique([k for t in vcat(ln, ld) for k in keys(t[3])]); by = k -> (k[1], string(k[2])))
    names = vcat(vars, [Symbol("__", vars[i], "_pow_", t) for (i, t) in keys_])
    allunique(names) || return r
    expvec(t) = vcat(t[2], [get(t[3], k, 0) for k in keys_])
    all_e = [expvec(t) for t in vcat(ln, ld)]
    shift = isempty(all_e) ? zeros(Int, length(names)) : [minimum(e[j] for e in all_e) for j in eachindex(names)]
    K = _nemo_ring(C)
    xs = [polyvar(v; base = K) for v in names]
    tonemo(ts) = sum((t[1] * prod((x^k for (x, k) in zip(xs, expvec(t) .- shift)); init = MultivariatePolynomial(1; base = K))
                      for t in ts); init = MultivariatePolynomial(0; base = K))
    Nn, Dn = tonemo(ln), tonemo(ld)
    g = gcd(Nn, Dn)
    isconstant(g) && iszero(shift) && return r               # nothing to cancel (a common monomial goes with the shift)
    Nq, Dq = divide_exact(Nn, g), divide_exact(Dn, g)
    X = _exponent_type(E)
    kind = length(vars) == 1 && V === Univariate ? Univariate : Multivariate
    back(q) = SparsePolynomial{C,E,kind}(vars, _unlift_terms(q, vars, keys_, X))
    return RationalFunction(back(Nq), back(Dq))
end

# the terms as (coefficient, constant parts of the exponents, Dict((variable index, parameter)
# => coefficient)); nothing when a coefficient is symbolic or an exponent not affine
function _lift_terms(ts)
    out = Tuple{Any,Vector{Int},Dict{Tuple{Int,Symbol},Int}}[]
    for (c, e) in ts
        n = _numeric_or_nothing(c)
        n === nothing && return nothing
        base = Int[]
        sym = Dict{Tuple{Int,Symbol},Int}()
        for (i, k) in enumerate(e)
            parts = _exponent_parts(k)
            parts === nothing && return nothing
            push!(base, parts[1])
            for (t, a) in parts[2]
                iszero(a) || (sym[(i, t)] = a)
            end
        end
        push!(out, (n, base, sym))
    end
    return out
end

# a Nemo polynomial in the variables and the lifted powers, back to terms over `vars`
function _unlift_terms(q::MultivariatePolynomial, vars, keys_, ::Type{X}) where {X}
    sv = collect(Symbol, AA.symbols(parent(q.p)))
    names = vcat(vars, [Symbol("__", vars[i], "_pow_", t) for (i, t) in keys_])
    where_ = Dict(s => findfirst(==(s), names) for s in sv)
    terms_ = Pair{Any,Vector{X}}[]
    for (c, e) in zip(AA.coefficients(q.p), AA.exponent_vectors(q.p))
        c0 = zeros(Int, length(vars))
        d = [Dict{Symbol,Int}() for _ in vars]
        for (s, k) in zip(sv, e)
            iszero(k) && continue
            j = where_[s]
            if j <= length(vars)
                c0[j] += k
            else
                (i, t) = keys_[j - length(vars)]
                d[i][t] = get(d[i], t, 0) + k
            end
        end
        push!(terms_, _tojulia(c) => X[_exponent_from_parts(X, c0[i], d[i]) for i in eachindex(vars)])
    end
    return terms_
end

function Base.show(io::IO, r::RationalFunction)
    print(io, "(", r.num, ") // (", r.den, ")")
end
