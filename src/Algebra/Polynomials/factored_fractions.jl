# Factored rational functions of the family Polynomial{C,E,V}, in three forms: the irreducible
# factors, the cyclotomic factors Φ_d(x^a) of monomials, and the generating-function form
# (denominator a product of binomials 1 - x^a); `simplify` cancels common factors. Part of
# alcyon.Algebra.Polynomials, its second loading stage (after symbolic_factorization.jl).
# Author: Zafeirakis Zafeirakopoulos (2026). The factorizations are Watt's maximal uniform
# factorizations of symbolic polynomials (symbolic_factorization.jl).

const _FORMS = (:irreducible, :cyclotomic, :generating_function)

"""
    FactoredRationalFunction{C,E,V}

A rational function of the family [`RationalFunction`](@ref)`{C,E,V}` as
`unit · Π n_i^(a_i) / Π d_j^(b_j)`, with `unit` a monomial with a coefficient (for symbolic or
Laurent exponents monomials are units; with exponents in `NN` a constant) and `num`, `den` the
pairs `(factor, multiplicity)` of irreducible polynomials (sparse polynomials of the family).
`form` (`:irreducible`, `:cyclotomic`, `:generating_function`) is the form in which it is
shown and taken apart ([`cyclotomic_form`](@ref), [`generating_function_form`](@ref)); the
factors are the same in every form.

Built by [`factor`](@ref)`(r::RationalFunction; form)`; [`simplify`](@ref) cancels the common
factors; `RationalFunction(f)` multiplies out.
"""
struct FactoredRationalFunction{C,E,V,P<:SparsePolynomial}
    form::Symbol
    unit::P
    num::Vector{Tuple{P,Int}}
    den::Vector{Tuple{P,Int}}
end

_to_sparse_like(p::SparsePolynomial) = p
_to_sparse_like(p::UnivariatePolynomial) = SparsePolynomial{coefficient_domain(p),_Algebra.NN,Univariate}(p)
_to_sparse_like(p::MultivariatePolynomial) = SparsePolynomial{coefficient_domain(p),_Algebra.NN,Multivariate}(p)

# the factors and the unit over common variables, as polynomials of one type
function _common(vars, ::Type{<:SparsePolynomial{C,E,V}}, p::SparsePolynomial) where {C,E,V}
    allv = sort!(unique!(vcat(collect(Symbol, vars), p.vars)))
    kind = V === Univariate && length(allv) == 1 ? Univariate : Multivariate
    return SparsePolynomial{C,E,kind}(allv, _embed(p, allv))
end

"""
    factor(r::RationalFunction; form = :irreducible, method = :binomial) -> FactoredRationalFunction

The numerator and the denominator of `r` factored into irreducible polynomials (for symbolic
exponents Watt's maximal uniform factorization, [`factorization`](@ref), with `method`
`:binomial` or `:sparse`; [DBLP:conf/dagstuhl/Watt06a](@cite)), without cancellation, in the
form `form`:

* `:irreducible`: `unit · Π n_i^(a_i) / Π d_j^(b_j)`, the irreducible factors;
* `:cyclotomic`: each factor that is a cyclotomic polynomial of a monomial, `λ x^b Φ_k(x^a)`
  (e.g. `x^n - 1 = Φ_1(x^n)`, `x^n + 1 = Φ_2(x^n)`, `x^(2n) + x^n + 1 = Φ_3(x^n)`), written as
  `Φ_k(x^a)`, the others as they are ([`cyclotomic_form`](@ref));
* `:generating_function`: the denominator as a product of binomials `Π (1 - x^(a_j))` and
  the remaining non-cyclotomic factors, the numerator expanded: the form of the generating
  functions of Polyhedral Omega ([`generating_function_form`](@ref)).

[`simplify`](@ref) then cancels the common factors and keeps the form.
"""
function factor(r::RationalFunction; form::Symbol = :irreducible, method::Symbol = :binomial)
    cite("DBLP:conf/dagstuhl/Watt06a")   # the factorization of symbolic polynomials
    form in _FORMS || throw(ArgumentError("form must be one of $(_FORMS), not :$form"))
    num, den = _to_sparse_like(numerator(r)), _to_sparse_like(denominator(r))
    vars = _all_vars([num, den])
    Fn, Fd = factorization(num; method), factorization(den; method)
    S = typeof(_common(vars, typeof(num), num))
    cvt(p) = _common(vars, S, p)::S
    unit = cvt(divide_exact(Fn.unit, Fd.unit))
    return FactoredRationalFunction{coefficient_domain(num),exponent_domain(num),variables_kind(unit),S}(
        form, unit, Tuple{S,Int}[(cvt(f), k) for (f, k) in Fn.factors], Tuple{S,Int}[(cvt(f), k) for (f, k) in Fd.factors])
end

"""
    simplify(f::FactoredRationalFunction) -> FactoredRationalFunction

`f` with the factors common to the numerator and the denominator cancelled (a factor and its
negative are the same up to the unit), in the same form.
"""
function simplify(f::FactoredRationalFunction{C,E,V,P}) where {C,E,V,P}
    unit = f.unit
    num = Dict{P,Int}(); den = Dict{P,Int}()
    for (g, k) in f.num
        num[g] = get(num, g, 0) + k
    end
    for (g, k) in f.den
        h = haskey(num, g) ? g : haskey(num, -g) ? -g : nothing
        if h === nothing
            den[g] = get(den, g, 0) + k
            continue
        end
        c = min(num[h], k)
        h != g && isodd(c) && (unit = -unit)                    # g = -h
        num[h] -= c
        num[h] == 0 && delete!(num, h)
        k - c > 0 && (den[g] = get(den, g, 0) + k - c)
    end
    sorted(d) = sort!([(g, k) for (g, k) in d]; by = x -> string(x[1]))
    return FactoredRationalFunction{C,E,V,P}(f.form, unit, sorted(num), sorted(den))
end

"""
    RationalFunction(f::FactoredRationalFunction) -> RationalFunction

The rational function `unit · Π n_i^(a_i) // Π d_j^(b_j)`, multiplied out.
"""
RationalFunction(f::FactoredRationalFunction) =
    (f.unit * prod(g^k for (g, k) in f.num; init = one(f.unit))) // prod(g^k for (g, k) in f.den; init = one(f.unit))

Base.:(==)(a::FactoredRationalFunction, b::FactoredRationalFunction) =
    a.unit == b.unit && Set(a.num) == Set(b.num) && Set(a.den) == Set(b.den)

# ---------------------------------------------------------------------------------------------
# Cyclotomic polynomials of monomials: f = λ x^b Φ_k(x^a)

function _totient(n::Integer)
    r, m, p = n, n, 2
    while p * p <= m
        if m % p == 0
            while m % p == 0
                m ÷= p
            end
            r -= r ÷ p
        end
        p += 1
    end
    m > 1 && (r -= r ÷ m)
    return r
end

# the coefficients of Φ_k (ascending), from Nemo
function _cyclotomic_coeffs(k::Integer)
    R, y = Nemo.polynomial_ring(Nemo.ZZ, :y; cached = true)
    c = Nemo.cyclotomic(k, y)
    return [BigInt(Nemo.coeff(c, j)) for j in 0:Nemo.degree(c)]
end

# the exponent vectors of a factor as vectors of polynomial forms
_pvec(p::SparsePolynomial, e) = [polynomial_form(k) for k in e]
_pvsub(a, b) = [Arithmetic._padd(x, y, -1) for (x, y) in zip(a, b)]
_pvscale(a, c) = [Arithmetic._pscale(x, c) for x in a]
_pviszero(a) = all(isempty, a)
# the rational r with a = r·b (b ≠ 0), or nothing
function _pvratio(a, b)
    i = findfirst(!isempty, b)
    m, cb = first(b[i])
    r = get(a[i], m, zero(Rational{BigInt})) // cb
    _pvscale(b, r) == a || return nothing
    return r
end
# the canonical direction of a: its first non-zero component's leading coefficient positive
function _pvsign(a)
    i = findfirst(!isempty, a)
    i === nothing && return 1
    ms = sort!(collect(keys(a[i])); by = m -> (-sum(last, m; init = 0), string(m)))
    return sign(a[i][ms[1]])
end

"""
    cyclotomic_kind(f::SparsePolynomial) -> (k, a, b, λ) or nothing

Whether `f = λ x^b Φ_k(x^a)` for a cyclotomic polynomial `Φ_k`, a monomial `x^a` (its
exponent vector `a`, integer-valued, in a canonical direction) and a monomial `λ x^b`:
the order `k`, `a`, `b` (vectors of polynomial forms over `vars(f)`) and `λ`; `nothing`
otherwise. E.g. `x^n + 1` is `Φ_2(x^n)`, `x^(2n) + x^n + 1` is `Φ_3(x^n)`.
"""
function cyclotomic_kind(f::SparsePolynomial)
    length(f.terms) >= 2 || return nothing
    es = [_pvec(f, e) for (_, e) in f.terms]
    cs = Rational{BigInt}[]
    for (c, _) in f.terms
        v = _numeric_or_nothing(c)
        v === nothing && return nothing          # a symbolic coefficient
        push!(cs, Rational{BigInt}(v))
    end
    d2 = _pvsub(es[2], es[1])
    rs = Rational{BigInt}[]
    for e in es
        r = _pvratio(_pvsub(e, es[1]), d2)
        r === nothing && return nothing
        push!(rs, r)
    end
    # a = (g / L) d2 with the integer steps k_t of gcd 1, in the canonical direction
    s = rs .- minimum(rs)
    L = reduce(lcm, denominator.(s); init = big(1))
    ks = [numerator(x * L) for x in s]
    g = reduce(gcd, ks; init = big(0))
    a = _pvscale(d2, g // L)
    if _pvsign(a) < 0
        a = _pvscale(a, -1)
        ks = maximum(ks) .- ks
        rs = -rs
    end
    ks = ks .÷ g
    i0 = argmin(ks)
    b = es[i0]
    all(x -> Arithmetic.is_integer_valued(x), a) || return nothing
    deg = Int(maximum(ks))
    coeffs = zeros(Rational{BigInt}, deg + 1)
    for (c, k) in zip(cs, ks)
        coeffs[Int(k)+1] += c
    end
    λ = coeffs[end]
    for k in 1:max(2, 2 * deg^2 + 2)
        _totient(k) == deg || continue
        φ = _cyclotomic_coeffs(k)
        length(φ) == deg + 1 && all(coeffs .== λ .* φ) && return (k, a, b, λ)
    end
    return nothing
end

# a polynomial Σ c_j x^(j a) (+ shift b) of the type S
function _monomial_poly(::Type{<:SparsePolynomial{C,E,V}}, vars, coeffs, a, b = nothing) where {C,E,V}
    X = _exponent_type(E)
    T = _coefficient_type(C)
    terms = Pair{T,Vector{X}}[]
    for (j, c) in enumerate(coeffs)
        iszero(c) && continue
        ex = _pvscale(a, j - 1)
        b === nothing || (ex = [Arithmetic._padd(x, y) for (x, y) in zip(ex, b)])
        push!(terms, convert(T, c) => X[_exponent_value(X, x) for x in ex])
    end
    return SparsePolynomial{C,E,V}(collect(Symbol, vars), terms)
end
_unit_monomial(::Type{S}, vars, λ, b) where {S} =
    _monomial_poly(S, vars, [λ], [Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}() for _ in vars], b)

"""
    cyclotomic_form(f::FactoredRationalFunction) -> (unit, num, den)

The factors of `f` with each cyclotomic polynomial of a monomial recognized
([`cyclotomic_kind`](@ref)): `num`, `den` vectors of `(kind, factor, multiplicity)` with `kind`
`(k, monomial)` for a factor `Φ_k(monomial)` (the factor polynomial is then `Φ_k(monomial)`
itself) or `nothing`; `unit` collects the monomials `λ x^b` of the recognized factors.
"""
function cyclotomic_form(f::FactoredRationalFunction{C,E,V,P}) where {C,E,V,P}
    vars = f.unit.vars
    unit = f.unit
    out(list, sgn) = begin
        res = Tuple{Any,P,Int}[]
        for (g, m) in list
            kd = cyclotomic_kind(g)
            if kd === nothing
                push!(res, (nothing, g, m))
                continue
            end
            k, a, b, λ = kd
            u = _monomial_poly(P, vars, [0, 1], a)
            phi = _monomial_poly(P, vars, _cyclotomic_coeffs(k), a)
            mono = _unit_monomial(P, vars, λ, b)^m
            unit = sgn > 0 ? unit * mono : divide_exact(unit, mono)
            push!(res, ((k, u), _common(vars, P, phi)::P, m))
        end
        res
    end
    num = out(f.num, 1)
    den = out(f.den, -1)
    return (unit = unit, num = num, den = den)
end

"""
    generating_function_form(f::FactoredRationalFunction) -> (numerator, binomials, others)

`f` as `numerator / (Π (1 - x^(a_j))^(m_j) · Π others)`: the cyclotomic factors of the
denominator in each monomial `u = x^a` are covered by binomials `1 - u^K` (`K` the lcm of their
orders, as often as needed; the cyclotomic factors `Φ_k(u)`, `k | K`, that are not in the
denominator go to the numerator), the other factors of the denominator stay (`others`, pairs
`(factor, multiplicity)`), and the numerator is expanded (with the unit). `binomials` are the
pairs `(1 - x^a, multiplicity)`.
"""
function generating_function_form(f::FactoredRationalFunction{C,E,V,P}) where {C,E,V,P}
    cf = cyclotomic_form(f)
    vars = f.unit.vars
    # by monomial u: the multiplicities of the orders k
    groups = Dict{P,Dict{Int,Int}}()
    others = Tuple{P,Int}[]
    for (kind, g, m) in cf.den
        if kind === nothing
            push!(others, (g, m))
        else
            k, u = kind
            d = get!(groups, u, Dict{Int,Int}())
            d[k] = get(d, k, 0) + m
        end
    end
    binomials = Dict{P,Int}()
    extra = P[]                    # cyclotomic factors multiplied into the numerator
    nb = 0
    for (u, mult) in groups
        a = _pvec(u, u.terms[1].second)
        while any(>(0), values(mult))
            K = reduce(lcm, (k for (k, m) in mult if m > 0))
            B = _monomial_poly(P, vars, vcat([1], zeros(Int, K - 1), [-1]), a)     # 1 - u^K
            binomials[B] = get(binomials, B, 0) + 1
            nb += 1
            for k in 1:K
                K % k == 0 || continue
                if get(mult, k, 0) > 0
                    mult[k] -= 1
                else
                    push!(extra, _monomial_poly(P, vars, _cyclotomic_coeffs(k), a))
                end
            end
        end
    end
    # Π binomials = (-1)^nb Π Φ over all covered orders
    N = cf.unit * prod(g^m for (_, g, m) in cf.num; init = one(cf.unit)) * prod(extra; init = one(cf.unit))
    isodd(nb) && (N = -N)
    sorted(d) = sort!([(g, k) for (g, k) in d]; by = x -> string(x[1]))
    return (numerator = N, binomials = sorted(binomials), others = sort!(others; by = x -> string(x[1])))
end

function Base.show(io::IO, f::FactoredRationalFunction)
    pw(g, k) = k == 1 ? "($g)" : "($g)^$k"
    if f.form === :generating_function
        gf = generating_function_form(f)
        den = vcat([pw(g, k) for (g, k) in gf.binomials], [pw(g, k) for (g, k) in gf.others])
        print(io, "(", gf.numerator, ") / ", isempty(den) ? "1" : join(den, " · "))
    elseif f.form === :cyclotomic
        cf = cyclotomic_form(f)
        show1((kind, g, k)) = kind === nothing ? pw(g, k) :
            (s = "Φ_$(kind[1])($(kind[2]))"; k == 1 ? s : "$s^$k")
        num = [show1(t) for t in cf.num]
        den = [show1(t) for t in cf.den]
        print(io, "(", cf.unit, ")", isempty(num) ? "" : " · " * join(num, " · "),
              isempty(den) ? "" : " / (" * join(den, " · ") * ")")
    else
        num = [pw(g, k) for (g, k) in f.num]
        den = [pw(g, k) for (g, k) in f.den]
        print(io, "(", f.unit, ")", isempty(num) ? "" : " · " * join(num, " · "),
              isempty(den) ? "" : " / (" * join(den, " · ") * ")")
    end
end
