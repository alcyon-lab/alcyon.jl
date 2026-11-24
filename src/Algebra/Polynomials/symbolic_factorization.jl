# GCD, factorization and square-free factorization of symbolic polynomials: polynomials whose
# exponents are integer-valued polynomials in parameters (`SparsePolynomial{C,E,V}` with
# `E = AffineSymbolic{ZZ}` or `Symbolic{ZZ}`; `E = ZZ`: Laurent polynomials), with coefficients
# that may be integer powers with symbolic exponents (`16^n - 81^m`). Part of
# alcyon.Algebra.Polynomials, its second loading stage (`_load_symbolic_algorithms`, after
# alcyon.Arithmetic, which defines the symbolic values).
# Author: Zafeirakis Zafeirakopoulos (2026), implementing
#  - S. M. Watt, "Two Families of Algorithms for Symbolic Polynomials" (2006/2007): the extension
#    algorithms (change of basis to the binomial basis, the powers lifted to new variables) for
#    the GCD and the factorization; symbolic exponents on integer coefficients by a coprime
#    basis; monomials are units (the results are Watt's maximal uniform gcd / factorization);
#  - S. M. Watt, "Symbolic Polynomials with Sparse Exponents" (2008): the substitution
#    x ↦ X^((d!)^p) instead of the binomial basis, with regrouping of the factors;
#  - E. Bach, J. Driscoll, J. Shallit, "Factor refinement" (1993): the coprime basis.
# With affine exponents (the case of Polyhedral Omega with a symbolic right-hand side) the
# binomial and the power bases agree, and the lifting is one new variable per power x^t.

using ...Arithmetic: Symbolic, AffineSymbolic, SymbolicExpression, polynomial_form,
    binomial_basis, from_binomial_basis
import ...Arithmetic
using ...Citation: cite


# ---------------------------------------------------------------------------------------------
# Coefficients: a rational times powers of integers with symbolic exponents

# a coefficient as a sum of terms (rational, Dict(base => exponent polynomial)); nothing if it
# has other symbols
_coef_terms(c::Union{Integer,Rational}) = [(Rational{BigInt}(c), Dict{BigInt,Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}}())]
_coef_terms(c::Nemo.QQFieldElem) = _coef_terms(Rational{BigInt}(c))
_coef_terms(c::Nemo.ZZRingElem) = _coef_terms(BigInt(c))
function _coef_terms(c::AffineSymbolic)
    Arithmetic.issymbolic(c) && return nothing
    return _coef_terms(c.constant)
end
_coef_terms(c::SymbolicExpression) = isempty(c.bound) ? _cparse(c.val) : nothing
_coef_terms(c) = nothing

_cparse(e::Union{Integer,Rational}) = _coef_terms(e)
_cparse(e) = nothing
function _cparse(e::Expr)
    (e.head === :call && length(e.args) >= 2) || return nothing
    op = e.args[1]
    if op === :^ && length(e.args) == 3 && e.args[2] isa Union{Integer,Rational}
        b = Rational{BigInt}(e.args[2])
        b > 0 || return nothing
        x = polynomial_form(e.args[3])
        x === nothing && return nothing
        d = Dict{BigInt,Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}}()
        numerator(b) > 1 && (d[numerator(b)] = x)
        denominator(b) > 1 && (d[denominator(b)] = Arithmetic._pscale(x, -1))
        return [(one(Rational{BigInt}), d)]
    end
    parts = [_cparse(a) for a in e.args[2:end]]
    any(isnothing, parts) && return nothing
    op === :+ && return reduce(vcat, parts)
    op === :- && length(parts) == 1 && return [(-c, d) for (c, d) in parts[1]]
    op === :- && length(parts) == 2 && return vcat(parts[1], [(-c, d) for (c, d) in parts[2]])
    if op === :*
        r = [(one(Rational{BigInt}), Dict{BigInt,Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}}())]
        for p in parts
            r = [(c1 * c2, mergewith(Arithmetic._padd, d1, d2)) for (c1, d1) in r for (c2, d2) in p]
        end
        return r
    end
    if op in (:/, ://) && length(parts) == 2 && length(parts[2]) == 1 && isempty(parts[2][1][2])
        k = parts[2][1][1]
        return [(c // k, d) for (c, d) in parts[1]]
    end
    return nothing
end

"""
    coprime_basis(xs) -> Vector{BigInt}

A basis of pairwise coprime integers `> 1`, none of them a perfect power, such that every
positive integer of `xs` is a product of powers of its elements: factor refinement
[DBLP:journals/jal/BachDS93](@cite) (only integer gcds and integer roots, no factorization), as
Watt uses it for symbolic exponents on integer coefficients
[DBLP:conf/dagstuhl/Watt06a](@cite): from `{70, 105}` the basis `{2, 3, 35}`.
"""
function coprime_basis(xs)
    cite("DBLP:journals/jal/BachDS93")   # factor refinement
    L = BigInt[x for x in unique(BigInt.(xs)) if x > 1]
    while true
        found = false
        for i in eachindex(L), j in i+1:length(L)
            g = gcd(L[i], L[j])
            if g > 1
                rest = [L[k] for k in eachindex(L) if k != i && k != j]
                L = BigInt[x for x in unique(vcat(rest, [g, L[i] ÷ g, L[j] ÷ g])) if x > 1]
                found = true
                break
            end
        end
        found || break
    end
    # no perfect powers: c = r^k becomes r (the same primes, so still coprime)
    return sort!(unique!([_perfect_root(c) for c in L]))
end
function _perfect_root(c::BigInt)
    for k in floor(Int, log2(c)):-1:2
        r = BigInt(round(BigFloat(c)^(1 / k)))
        for s in (r - 1, r, r + 1)
            s > 1 && s^k == c && return _perfect_root(s)
        end
    end
    return c
end
# b as Π basis[j]^k_j
function _in_basis(b::BigInt, basis)
    ks = zeros(Int, length(basis))
    for (j, r) in enumerate(basis)
        while b % r == 0
            b ÷= r
            ks[j] += 1
        end
    end
    b == 1 || throw(ArgumentError("internal: $b is not a product of the coprime basis"))
    return ks
end

# ---------------------------------------------------------------------------------------------
# The lifting: symbolic polynomials -> Nemo polynomials in new variables, and back

# a symbolic polynomial as "generalized terms": (rational, Dict(variable => exponent
# polynomial)); the variables are those of the polynomial and `_base_r` for the coefficient
# powers r^e
_base_var(r) = Symbol("_base_", r)
function _general_terms(p::SparsePolynomial, basis_ref)
    out = Tuple{Rational{BigInt},Dict{Symbol,Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}}}[]
    for (c, e) in p.terms
        ct = _coef_terms(c)
        ct === nothing && throw(ArgumentError("symbolic coefficients other than powers of integers ($c) are not supported"))
        ex = Dict{Symbol,Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}}()
        for (v, k) in zip(p.vars, e)
            f = polynomial_form(k)
            f === nothing && throw(ArgumentError("the exponent $k is not a polynomial in the parameters"))
            isempty(f) || (ex[v] = f)
        end
        for (q, d) in ct
            union!(basis_ref, keys(d))
            push!(out, (q, merge(ex, Dict{Symbol,Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}}(Symbol("_rawbase_", b) => x
                                                      for (b, x) in d))))
        end
    end
    return out
end
# the raw integer bases rewritten in the coprime basis: b^x = Π r_j^(k_j x)
function _rebase(terms, basis)
    out = Tuple{Rational{BigInt},Dict{Symbol,Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}}}[]
    for (q, d) in terms
        nd = Dict{Symbol,Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}}()
        for (v, x) in d
            s = string(v)
            if startswith(s, "_rawbase_")
                b = parse(BigInt, s[length("_rawbase_")+1:end])
                for (r, k) in zip(basis, _in_basis(b, basis))
                    k == 0 && continue
                    w = _base_var(r)
                    nd[w] = Arithmetic._padd(get(nd, w, Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}()), Arithmetic._pscale(x, k))
                end
            else
                nd[v] = x
            end
        end
        push!(out, (q, filter(kv -> !isempty(kv.second), nd)))
    end
    return out
end

# the lifting of one variable's exponents: (:binomial) the binomial basis, one new variable per
# non-constant basis element; (:sparse) the exponents times L = (d!)^p in the power basis
struct _Lift
    method::Symbol
    keys::Dict{Symbol,Vector{Vector{Pair{Symbol,Int}}}}      # variable => its non-constant basis elements
    L::Dict{Symbol,BigInt}                # variable => multiplier (1 for :binomial)
end
_lifted_name(v, key::Vector{Pair{Symbol,Int}}) = isempty(key) ? v :
    Symbol("_", v, "__", join(("$(s)$(j)" for (s, j) in key), "_"))

# the coordinates of an exponent polynomial x of the variable v in the lifting
function _coords(l::_Lift, v, x::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}})
    if l.method === :binomial
        b = binomial_basis(x)
        all(isinteger, values(b)) || throw(ArgumentError("the exponent $(Arithmetic._polyform_expr(x)) of $v is not integer-valued"))
        return Dict{Vector{Pair{Symbol,Int}},BigInt}(k => numerator(c) for (c, k) in ((c, k) for (k, c) in b))
    else
        y = Arithmetic._pscale(x, l.L[v])
        all(isinteger, values(y)) || throw(ArgumentError("internal: (d!)^p times $(Arithmetic._polyform_expr(x)) is not integral"))
        return Dict{Vector{Pair{Symbol,Int}},BigInt}(k => numerator(c) for (k, c) in y)
    end
end

function _make_lift(method, termsets)
    method in (:binomial, :sparse) || throw(ArgumentError("method must be :binomial or :sparse, not :$method"))
    keys_ = Dict{Symbol,Set{Vector{Pair{Symbol,Int}}}}()
    deg = Dict{Symbol,Int}()
    params = Dict{Symbol,Set{Symbol}}()
    for ts in termsets, (_, d) in ts, (v, x) in d
        s = get!(keys_, v, Set{Vector{Pair{Symbol,Int}}}())
        P = get!(params, v, Set{Symbol}())
        for (m, _) in x
            for (n, k) in m
                push!(P, n)
                deg[v] = max(get(deg, v, 0), k)
            end
        end
        if method === :binomial
            for (k, _) in binomial_basis(x)
                isempty(k) || push!(s, k)
            end
        else
            for (m, _) in x
                isempty(m) || push!(s, m)
            end
        end
    end
    L = Dict{Symbol,BigInt}(v => method === :sparse ? factorial(big(get(deg, v, 0)))^length(get(params, v, Set{Symbol}())) : big(1)
                            for v in keys(keys_))
    return _Lift(method, Dict(v => sort!(collect(s); by = string) for (v, s) in keys_), L)
end

# all lifted variable names, sorted
_lifted_vars(l::_Lift) = sort!(unique!(vcat([vcat(_lifted_name(v, Vector{Pair{Symbol,Int}}()), [_lifted_name(v, k) for k in ks])
                                             for (v, ks) in l.keys]...)))

# a term as a lifted exponent Dict(lifted name => integer)
function _lift_term(l::_Lift, d::Dict{Symbol,Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}})
    out = Dict{Symbol,BigInt}()
    for (v, x) in d
        for (k, c) in _coords(l, v, x)
            iszero(c) && continue
            n = _lifted_name(v, k)
            out[n] = get(out, n, big(0)) + c
        end
    end
    return out
end

# the generalized terms -> a Nemo polynomial over QQ in the lifted variables, shifted to
# non-negative exponents; returns (polynomial, shift Dict)
function _to_nemo(l::_Lift, terms, names)
    lifted = [(q, _lift_term(l, d)) for (q, d) in terms]
    # the true minimum (monomials are units: a common monomial is taken out entirely)
    shift = Dict{Symbol,BigInt}(n => isempty(lifted) ? big(0) : minimum(get(e, n, big(0)) for (_, e) in lifted) for n in names)
    xs = Dict(n => polyvar(n) for n in names)
    P = MultivariatePolynomial(0)
    for (q, e) in lifted
        m = MultivariatePolynomial(q)
        for n in names
            k = get(e, n, big(0)) - shift[n]
            k > 0 && (m *= xs[n]^Int(k))
        end
        P += m
    end
    return P, shift
end

# a lifted exponent Dict -> Dict(variable => exponent polynomial) (rational coefficients for
# :sparse before the regrouping)
function _unlift_exponent(l::_Lift, e::Dict{Symbol,BigInt})
    out = Dict{Symbol,Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}}()
    for (v, ks) in l.keys
        acc = Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}()
        for k in vcat([Vector{Pair{Symbol,Int}}()], ks)
            c = get(e, _lifted_name(v, k), big(0))
            iszero(c) || (acc[k] = c)
        end
        isempty(acc) && continue
        x = l.method === :binomial ? from_binomial_basis(acc) : Arithmetic._pscale(acc, 1 // l.L[v])
        isempty(x) || (out[v] = x)
    end
    return out
end

# the terms of a Nemo polynomial in the lifted variables, with an extra lifted exponent offset
function _nemo_terms(P::MultivariatePolynomial, offset::Dict{Symbol,BigInt} = Dict{Symbol,BigInt}())
    sv = collect(Symbol, AA.symbols(parent(P.p)))
    out = Tuple{Rational{BigInt},Dict{Symbol,BigInt}}[]
    for (c, e) in zip(AA.coefficients(P.p), AA.exponent_vectors(P.p))
        d = copy(offset)
        for (n, k) in zip(sv, e)
            k == 0 || (d[n] = get(d, n, big(0)) + k)
        end
        push!(out, (Rational{BigInt}(_tojulia(c)), d))
    end
    return out
end

# generalized terms (rational, Dict(variable => exponent polynomial)) -> a SparsePolynomial of
# the type of `like`: the base variables `_base_r` go back into the coefficients as r^e
function _from_general(::Type{<:SparsePolynomial{C,E,V}}, vars, terms) where {C,E,V}
    X = _exponent_type(E)
    grouped = Dict{Vector{Any},Any}()
    order = Vector{Any}[]
    for (q, d) in terms
        ex = Any[_exponent_value(X, get(d, v, Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}())) for v in vars]
        coef = _coefficient_value(C, q, Dict(parse(BigInt, string(v)[length("_base_")+1:end]) => x
                                               for (v, x) in d if startswith(string(v), "_base_")))
        if haskey(grouped, ex)
            grouped[ex] = grouped[ex] + coef
        else
            grouped[ex] = coef
            push!(order, ex)
        end
    end
    T = _coefficient_type(C)
    kind = V === Univariate && length(vars) == 1 ? Univariate : Multivariate
    return SparsePolynomial{C,E,kind}(collect(Symbol, vars), [convert(T, grouped[ex]) => ex for ex in order])
end

function _exponent_value(::Type{X}, x::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}) where {X}
    if X <: Integer
        Arithmetic._pisconstant(x) || throw(ArgumentError("a symbolic exponent in a polynomial with exponents in $X"))
        return X(Arithmetic._pconstant_value(x))
    end
    D = X <: Symbolic ? _symbolic_domain(X) : _Algebra.ZZ
    v = Arithmetic._from_polyform(D, x)
    return convert(X, v)
end
_symbolic_domain(::Type{<:Symbolic{D}}) where {D} = D

function _coefficient_value(::Type{C}, q, powers::Dict) where {C}
    isempty(powers) && return q
    C <: Symbolic || throw(ArgumentError("symbolic powers in the coefficients need a symbolic coefficient domain, not $C"))
    D = _symbolic_domain(C)
    factors = Any[_plain_rational(q)]
    for b in sort!(collect(keys(powers)))
        x = powers[b]
        if Arithmetic._pisconstant(x)
            factors[1] = factors[1] * Rational{BigInt}(b)^Int(Arithmetic._pconstant_value(x))
        else
            push!(factors, Expr(:call, :^, Int(b), Arithmetic._polyform_expr(x)))
        end
    end
    val = length(factors) == 1 ? factors[1] : isone(factors[1]) ? (length(factors) == 2 ? factors[2] : Expr(:call, :*, factors[2:end]...)) :
          Expr(:call, :*, factors...)
    return Symbolic{D}(val)
end
_plain_rational(q::Rational) = isone(denominator(q)) ? numerator(q) : q

# ---------------------------------------------------------------------------------------------
# The extension algorithms

# the symbolic polynomials -> (lifting, lifted names, Nemo polynomials, shifts), with the common
# coprime basis of the coefficient powers
function _lift_all(ps::Vector{<:SparsePolynomial}; method::Symbol = :binomial)
    raw = Set{BigInt}()
    gts = [_general_terms(p, raw) for p in ps]
    basis = coprime_basis(collect(raw))
    gts = [_rebase(t, basis) for t in gts]
    l = _make_lift(method, gts)
    names = _lifted_vars(l)
    nemo = [_to_nemo(l, t, names) for t in gts]
    return l, names, nemo
end

_all_vars(ps) = sort!(unique!(vcat([p.vars for p in ps]...)))

# a lifted Nemo polynomial (with an offset) back to a SparsePolynomial
function _back(::Type{S}, vars, l::_Lift, P::MultivariatePolynomial, offset = Dict{Symbol,BigInt}()) where {S}
    terms = [(q, _unlift_exponent(l, e)) for (q, e) in _nemo_terms(P, offset)]
    return _from_general(S, vars, terms)
end

# the regrouping of the sparse method: the finest grouping of the lifted factors (with
# multiplicity) into products whose exponent differences are integer-valued after the division
# by L; returns the groups (vectors of factors) and the leftover factors
function _regroup(l::_Lift, factors::Vector)
    valid(G) = begin
        P = prod(G)
        ts = _nemo_terms(P)
        e0 = _unlift_exponent(l, ts[1][2])
        all(ts) do (_, e)
            ex = _unlift_exponent(l, e)
            all(Arithmetic.is_integer_valued(Arithmetic._padd(get(ex, v, Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}()),
                                                              get(e0, v, Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}()), -1))
                for v in union(keys(ex), keys(e0)))
        end
    end
    remaining = collect(eachindex(factors))
    groups = Vector{Vector{eltype(factors)}}()
    size = 1
    while !isempty(remaining) && size <= length(remaining)
        found = false
        for comb in _combinations(remaining, size)
            if valid([factors[i] for i in comb])
                push!(groups, [factors[i] for i in comb])
                remaining = setdiff(remaining, comb)
                found = true
                break
            end
        end
        found ? (size = 1) : (size += 1)
    end
    return groups, [factors[i] for i in remaining]
end
function _combinations(xs, k)
    k == 0 && return [Int[]]
    isempty(xs) && return Vector{Int}[]
    out = Vector{Int}[]
    for (i, x) in enumerate(xs)
        for rest in _combinations(xs[i+1:end], k - 1)
            push!(out, vcat(x, rest))
        end
    end
    return out
end

# a group of lifted factors, normalized by the monomial of its first term: (symbolic factor,
# lifted monomial taken out)
function _normalized_group(l::_Lift, G)
    P = prod(G)
    ts = _nemo_terms(P)
    mu = ts[1][2]
    neg = Dict{Symbol,BigInt}(n => -k for (n, k) in mu)
    return P, neg, mu
end

"""
    factorization(p::SparsePolynomial; method = :binomial) -> (unit, factors)

Watt's maximal uniform factorization of the symbolic polynomial `p`: `p = unit · Π f_i^(m_i)`,
`unit` a monomial with a coefficient (monomials are units: the exponents may be negative),
`factors` the pairs `(f_i, m_i)` of irreducible symbolic polynomials. Under every evaluation of
the parameters the factors of the image group into the images of the `f_i`.

Exponents: affine (`AffineSymbolic{ZZ}`), integer-valued polynomials in the parameters
(`Symbolic{ZZ}`) or integers (`ZZ`, Laurent polynomials); coefficients: rationals, or (with a
`Symbolic{QQ}` coefficient domain) sums of rationals times integer powers with symbolic
exponents, e.g. `16^n - 81^m`, through a coprime basis of the bases ([`coprime_basis`](@ref)).

`method`:
* `:binomial` (default): Watt's extension algorithm [DBLP:conf/dagstuhl/Watt06a](@cite): the
  exponents in the binomial basis (which makes the fixed divisors explicit, e.g.
  `x^(n^2 + n) - 1` is a difference of squares), each power `x^C(n,j)` a new variable, the
  factorization of Nemo, the powers put back. With affine exponents this is one new variable per
  power `x^t`. The fastest in Malenfant's comparison (MSc thesis, Western Ontario, 2007);
* `:sparse`: Watt's sparse-exponent variant ("Symbolic Polynomials with Sparse Exponents",
  2008): the substitution `x ↦ X^((d!)^p)` keeps the exponents sparse (power basis), and the
  factors of the image are regrouped into the finest products with integer-valued exponents.
"""
function factorization(p::SparsePolynomial{C,E,V}; method::Symbol = :binomial) where {C,E,V}
    cite("DBLP:conf/dagstuhl/Watt06a")   # the extension algorithm for the factorization
    vars = _all_vars([p])
    l, names, nemo = _lift_all([p]; method)
    P, shift = nemo[1]
    iszero(P) && throw(ArgumentError("the factorization of zero"))
    F = Nemo.factor(P.p)
    neg = Dict{Symbol,BigInt}(n => k for (n, k) in shift)         # p = unit · X^shift · Π factors
    flist = Tuple{MultivariatePolynomial,Int}[]
    for (f, k) in F
        AA.is_constant(f) && continue
        fm = MultivariatePolynomial(f)
        if length(AA.terms(f)) == 1                               # a monomial: a unit
            for (_, e) in _nemo_terms(fm)
                for (n, a) in e
                    neg[n] = get(neg, n, big(0)) + a * k
                end
            end
            continue
        end
        push!(flist, (fm, k))
    end
    c = Rational{BigInt}(_tojulia(AA.constant_coefficient(AA.unit(F))))
    factors = Tuple{SparsePolynomial{C,E,V},Int}[]
    if method === :binomial
        for (fm, k) in flist
            push!(factors, (_back(SparsePolynomial{C,E,V}, vars, l, fm), k))
        end
    else
        expanded = vcat([fill(fm, k) for (fm, k) in flist]...)
        groups, left = _regroup(l, expanded)
        isempty(left) || throw(ArgumentError("internal: factors that do not regroup"))
        counts = Dict{Any,Int}()
        for G in groups
            Pg, gneg, _ = _normalized_group(l, G)
            g = _canonical(SparsePolynomial{C,E,V}, vars, _back(SparsePolynomial{C,E,V}, vars, l, Pg, gneg))
            counts[g] = get(counts, g, 0) + 1
        end
        append!(factors, [(g, k) for (g, k) in counts])
        # the unit: p divided by the product of the canonical factors (a monomial)
        unit = divide_exact(p, prod(g^k for (g, k) in factors; init = one(p)))
        return (unit = unit, factors = sort!(factors; by = f -> string(f[1])))
    end
    unit = _from_general(SparsePolynomial{C,E,V}, vars, [(c, _unlift_exponent(l, neg))])
    return (unit = unit, factors = sort!(factors; by = f -> string(f[1])))
end

"""
    factor(p::SparsePolynomial; method = :binomial) -> Vector{Tuple{SparsePolynomial,Int}}

The irreducible factors of the symbolic polynomial `p` with their multiplicities (the unit, a
monomial with a coefficient, is dropped): see [`factorization`](@ref) for the methods and the
references.
"""
factor(p::SparsePolynomial; method::Symbol = :binomial) = factorization(p; method).factors

"""
    squarefree_factorization(p::SparsePolynomial; method = :binomial) -> Vector{Tuple{SparsePolynomial,Int}}

The square-free decomposition `p = unit · Π s_k^k` of the symbolic polynomial `p` (the unit
dropped), by the same extension method as [`factorization`](@ref) (Watt
[DBLP:conf/dagstuhl/Watt06a](@cite)): the pairs `(s_k, k)`, `s_k` square-free and pairwise
coprime.
"""
function squarefree_factorization(p::SparsePolynomial{C,E,V}; method::Symbol = :binomial) where {C,E,V}
    cite("DBLP:conf/dagstuhl/Watt06a")   # the extension algorithm (square-free decomposition)
    fs = factorization(p; method).factors
    bymult = Dict{Int,Vector{SparsePolynomial}}()
    for (f, k) in fs
        push!(get!(bymult, k, SparsePolynomial[]), f)
    end
    return sort!([(prod(v), k) for (k, v) in bymult]; by = last)
end

"""
    gcd(a::SparsePolynomial, b::SparsePolynomial; method = :binomial) -> SparsePolynomial

Watt's maximal uniform gcd of two symbolic polynomials: the largest symbolic polynomial whose
image divides the gcd of the images under every evaluation of the parameters (monomials are
units, so the result is defined up to a monomial with a coefficient). Methods as for
[`factorization`](@ref): `:binomial`, the extension algorithm
[DBLP:conf/dagstuhl/Watt06a](@cite) (the gcd of Nemo in the lifted variables), or `:sparse`, the
sparse-exponent substitution (the gcd of the images, factored and regrouped). E.g.
`gcd(x^(2n) - y^(2n), x^(3n) - y^(3n)) = x^n - y^n`.
"""
function Base.gcd(a::SparsePolynomial{C,E,V1}, b::SparsePolynomial{C,E,V2}; method::Symbol = :binomial) where {C,E,V1,V2}
    cite("DBLP:conf/dagstuhl/Watt06a")   # the extension algorithm for the GCD
    vars = _all_vars([a, b])
    V = length(vars) == 1 && V1 === Univariate && V2 === Univariate ? Univariate : Multivariate
    (iszero(a) || iszero(b)) && return iszero(a) ? b : a
    l, names, nemo = _lift_all([a, b]; method)
    G = gcd(nemo[1][1], nemo[2][1])
    if method === :binomial
        return _back(SparsePolynomial{C,E,V}, vars, l, G)
    end
    F = Nemo.factor(G.p)
    expanded = vcat([fill(MultivariatePolynomial(f), k) for (f, k) in F if !AA.is_constant(f) && length(AA.terms(f)) > 1]...)
    groups, _ = _regroup(l, expanded)      # factors of the image only: dropped
    isempty(groups) && return one(SparsePolynomial{C,E,V}(vars, [one(_coefficient_type(C)) => zeros(_exponent_type(E), length(vars))]))
    gs = [(_normalized_group(l, Gp)) for Gp in groups]
    return _canonical(SparsePolynomial{C,E,V}, vars, prod(_back(SparsePolynomial{C,E,V}, vars, l, Pg, neg) for (Pg, neg, _) in gs))
end

# the canonical representative of a symbolic polynomial up to monomials (units): its binomial
# lifting shifted to non-negative exponents, as the factors of the :binomial method are
function _canonical(::Type{S}, vars, g) where {S}
    l, _, nemo = _lift_all([g])
    return _back(S, vars, l, nemo[1][1])
end

# ---------------------------------------------------------------------------------------------
# Exponents in NN: ordinary polynomials (monomials are not units), by Nemo

# a Nemo-backed polynomial as a SparsePolynomial over `vars`, of kind V
function _sparse_over(::Type{<:SparsePolynomial{C,E,V}}, vars, q::MultivariatePolynomial) where {C,E,V}
    s = SparsePolynomial{C,E,Multivariate}(q)
    allv = sort!(unique!(vcat(collect(Symbol, vars), s.vars)))
    kind = V === Univariate && length(allv) == 1 ? Univariate : Multivariate
    return SparsePolynomial{C,E,kind}(allv, _embed(s, allv))
end

function factorization(p::SparsePolynomial{C,_Algebra.NN,V}; method::Symbol = :binomial) where {C,V}
    q = MultivariatePolynomial(p)
    iszero(q) && throw(ArgumentError("the factorization of zero"))
    F = Nemo.factor(q.p)
    c = Rational{BigInt}(_tojulia(AA.constant_coefficient(AA.unit(F))))
    factors = Tuple{SparsePolynomial,Int}[(_sparse_over(SparsePolynomial{C,_Algebra.NN,V}, p.vars, MultivariatePolynomial(f)), k)
                                          for (f, k) in F if !AA.is_constant(f)]
    unit = _constant_like(p, c)
    return (unit = unit, factors = factors)
end
function Base.gcd(a::SparsePolynomial{C,_Algebra.NN,V1}, b::SparsePolynomial{C,_Algebra.NN,V2};
                  method::Symbol = :binomial) where {C,V1,V2}
    vs = _all_vars([a, b])
    kind = length(vs) == 1 && V1 === V2 === Univariate ? Univariate : Multivariate
    return _sparse_over(SparsePolynomial{C,_Algebra.NN,kind}, vs, gcd(MultivariatePolynomial(a), MultivariatePolynomial(b)))
end

# ---------------------------------------------------------------------------------------------
# Exact division and the simplification of rational functions

"""
    divide_exact(a::SparsePolynomial, b::SparsePolynomial) -> SparsePolynomial

The quotient `a / b` of symbolic polynomials when `b` divides `a` uniformly (monomials are
units, so the quotient may have negative exponents); an error otherwise. By the lifting of
Watt's extension algorithm [DBLP:conf/dagstuhl/Watt06a](@cite).
"""
function divide_exact(a::SparsePolynomial{C,E,V1}, b::SparsePolynomial{C,E,V2}) where {C,E,V1,V2}
    cite("DBLP:conf/dagstuhl/Watt06a")
    E === _Algebra.NN &&
        return _sparse_over(SparsePolynomial{C,E,V1}, _all_vars([a, b]), divide_exact(MultivariatePolynomial(a), MultivariatePolynomial(b)))
    vars = _all_vars([a, b])
    V = length(vars) == 1 && V1 === Univariate && V2 === Univariate ? Univariate : Multivariate
    l, names, nemo = _lift_all([a, b])
    (A, sa), (B, sb) = nemo
    divides(A, B) || throw(ArgumentError("$b does not divide $a uniformly"))
    Q = divide_exact(A, B)
    offset = Dict{Symbol,BigInt}(n => get(sa, n, big(0)) - get(sb, n, big(0)) for n in names)
    return _back(SparsePolynomial{C,E,V}, vars, l, Q, offset)
end

"""
    simplify(r::RationalFunction) -> RationalFunction   (sparse polynomials)

For rational functions of sparse polynomials (exponents `AffineSymbolic{ZZ}`, `Symbolic{ZZ}`
or `ZZ`): numerator and denominator divided by Watt's maximal uniform gcd (the extension
algorithm [DBLP:conf/dagstuhl/Watt06a](@cite)), and the common monomial (a unit) moved so that
no variable power is in both: `(x^(2n) - y^(2n)) // (x^n - y^n) = x^n + y^n`,
`x^(n+1) y^m // (x^n y^(m+2)) = x // y^2`. A factor common only for some values of the
parameters, or a quotient with a symbolic number of terms (`(x^n - y^n) // (x - y)`), is not
found: `r` is returned unchanged.
"""
function simplify(r::RationalFunction{C,E,V,N,D}) where {C,E,V,N<:SparsePolynomial,D<:SparsePolynomial}
    cite("DBLP:conf/dagstuhl/Watt06a")   # the extension algorithm for the GCD
    E === _Algebra.NN && return _simplify_nn(r)
    num, den = r.num, r.den
    vars = _all_vars([num, den])
    kind = length(vars) == 1 && V === Univariate ? Univariate : Multivariate
    l, names, nemo = try
        _lift_all([num, den])
    catch err
        err isa ArgumentError || rethrow()
        return r                        # coefficients or exponents outside the model
    end
    (A, sa), (B, sb) = nemo
    G = gcd(A, B)
    A2, B2 = divide_exact(A, G), divide_exact(B, G)
    # the monomial X^(sa - sb): its positive part to the numerator, its negative part to the
    # denominator
    pos = Dict{Symbol,BigInt}(); neg = Dict{Symbol,BigInt}()
    for n in names
        t = get(sa, n, big(0)) - get(sb, n, big(0))
        t > 0 && (pos[n] = t)
        t < 0 && (neg[n] = -t)
    end
    nz(d) = filter(kv -> !iszero(kv.second), d)
    # nothing to cancel: no gcd and the given numerator and denominator have no monomial part
    isconstant(G) && isempty(nz(sa)) && isempty(nz(sb)) && return r
    return RationalFunction(_back(SparsePolynomial{C,E,kind}, vars, l, A2, pos),
                            _back(SparsePolynomial{C,E,kind}, vars, l, B2, neg))
end
_simplify_nn(r) = (g = gcd(r.num, r.den); RationalFunction(divide_exact(r.num, g), divide_exact(r.den, g)))
