# Rational generating functions: exact sums of terms
#
#     ( Σ_i c_i x^{a_i} ) / Π_j (1 − x^{b_j})          (a_i, b_j ∈ Z^n: Laurent exponents)
#
# the form of the generating functions of lattice points of rational polyhedra (Brion,
# Barvinok) and of LattE's `.rat` files: the multivariate generating function of a simplicial
# cone is Σ_{p ∈ fundamental parallelepiped} x^p / Π_j (1 − x^{ray_j}), and that of a polyhedron
# a signed sum of such terms.
#
# Part of alcyon.Algebra (module file src/Algebra/Algebra.jl). Consolidation step 4 (2026)
# unifies here the rational-function representations that existed in alcyon:
#  - İsmail Tapan's Polyhedral Omega implementation (https://github.com/ismltpn/POGA):
#    ComputeRationalFunction (an AbstractAlgebra fraction over QQ in x1, …, xn) and
#    ComputeRationalFunctionStr (a String); compatibility wrappers of `generating_function` in
#    src/Geometry/cones.jl from consolidation step 4 until 2026, when they were removed (see
#    `to_fraction`, `expression_string`).
#  - its Symbolics.jl version (the repository's `symbolic.jl` branch, İsmail Tapan):
#    ComputeRationalFunction in given (Symbolics.jl) variables and CallableRationalFunction
#    (in this file since the concept-placement pass); see `to_expression`.
#  - GFPolyhedraArithmetic (Betsani and Zafeirakis Zafeirakopoulos): the LattE `.rat` parsers
#    RatTerm/RatFunction (Benchmarks/RatParser.jl: coefficient 1; Code/becnhmarks/methods/BoT.jl
#    and BoTNemo.jl: signed coefficients), their exact `evaluate`, and their printing
#    (`monomial_str`, `join_signed`, `show`, from BoT.jl); see src/Combinatorics/latte.jl
#    for the parser and the writer `latte_string` (there since the concept-placement pass).
# The type, the arithmetic, the evaluation at poles by Laurent expansion and the lattice-point
# count are new (consolidation step 4).

import AbstractAlgebra: nvars

export RationalGeneratingFunction, RationalTerm, nvars, nterms, common_denominator,
    to_fraction, to_expression, expression_string, has_pole, CallableRationalFunction

# =============================================================================================
# Types
# =============================================================================================

"""
    RationalTerm{C}(exponents, coefficients, denominator)
    RationalTerm(c, a, denominator)

One term `(Σ_i c_i x^{a_i}) / Π_j (1 − x^{b_j})` of a [`RationalGeneratingFunction`](@ref):
the numerator monomials `exponents[i]` (integer vectors, negative entries allowed) with
`coefficients[i]` (exact: integers, rationals, Nemo numbers or numeric `alcyon.Arithmetic.Symbolic` values), and
the denominator vectors `denominator[j] = b_j` (nonzero). The order of the monomials and of the
denominator factors is kept (for printing); comparisons treat them as sets/multisets.
"""
struct RationalTerm{C}
    exponents::Vector{Vector{Int}}
    coefficients::Vector{C}
    denominator::Vector{Vector{Int}}
    function RationalTerm{C}(exponents::AbstractVector, coefficients::AbstractVector,
                             denominator::AbstractVector) where {C}
        length(exponents) == length(coefficients) ||
            throw(DimensionMismatch("$(length(exponents)) exponents and $(length(coefficients)) coefficients"))
        ex = Vector{Int}[_intvec(a) for a in exponents]
        den = Vector{Int}[_intvec(b) for b in denominator]
        any(iszero, den) && throw(ArgumentError("a denominator factor 1 - x^0 = 0"))
        return new{C}(ex, C[c for c in coefficients], den)
    end
end
RationalTerm(exponents::AbstractVector{<:AbstractVector}, coefficients::AbstractVector{C}, denominator::AbstractVector) where {C} =
    RationalTerm{C}(exponents, coefficients, denominator)
RationalTerm(c, a::AbstractVector{<:Real}, denominator::AbstractVector = Vector{Int}[]) =
    RationalTerm{typeof(c)}([a], [c], denominator)
# (disambiguation: real coefficient vectors)
RationalTerm(exponents::AbstractVector{<:AbstractVector}, coefficients::AbstractVector{C}, denominator::AbstractVector) where {C<:Real} =
    RationalTerm{C}(exponents, coefficients, denominator)

function _intvec(a::AbstractVector)
    return Int[(isinteger(x) ? Int(x) : throw(ArgumentError("non-integral exponent $x in $a"))) for x in a]
end

"""
    RationalGeneratingFunction{C}(terms; vars = [:x1, …, :xn])
    RationalGeneratingFunction(n::Integer)                 # zero, in n variables
    RationalGeneratingFunction(p::MultivariatePolynomial)  # a polynomial (no denominator)
    RationalGeneratingFunction(Dict(a => c, …); vars)      # a Laurent polynomial

An exact rational function given as a sum of terms `(Σ_i c_i x^{a_i}) / Π_j (1 − x^{b_j})`
([`RationalTerm`](@ref)) in the variables `vars` (Symbols; the default names are `x1, …, xn`,
those of Polyhedral Omega's output). This is the form of the generating function of the lattice
points of a polyhedron (a signed sum of generating functions of simplicial cones) and of
LattE's `.rat` files.

The terms are kept combined: terms with the same denominator (as a multiset) are merged, equal
monomials of a numerator add up, zero coefficients and empty terms are dropped (in the order of
first appearance). No other simplification is done, so `==` is equality of these combined
representations; compare as rational functions with `to_fraction(f) == to_fraction(g)`.

Operations: `+`, `-`, scalar `*`, `*` of two generating functions, `evaluate(f, pt)` (also
`f(pt)`, `f(x1, …, xn)`) exact, also at poles of single terms
(`alcyon.Geometry.count_lattice_points` evaluates at 1); [`common_denominator`](@ref);
conversions [`to_fraction`](@ref) (AbstractAlgebra), [`to_expression`](@ref) (e.g. Symbolics.jl
variables), [`CallableRationalFunction`](@ref), `alcyon.Combinatorics.latte_string` (LattE
`.rat` syntax), [`expression_string`](@ref) (fully parenthesized), `string`/`show`; simplification by
sparse interpolation: [`laurent_polynomial`](@ref), [`count_monomials`](@ref).

Consolidation step 4 (2026); see the header of src/Algebra/rational_functions.jl.
"""
struct RationalGeneratingFunction{C}
    vars::Vector{Symbol}
    terms::Vector{RationalTerm{C}}
    function RationalGeneratingFunction{C}(terms::AbstractVector; vars = nothing) where {C}
        ts = RationalTerm{C}[_convert_term(C, t) for t in terms]
        n = vars === nothing ? _nvars_of(ts) : length(vars)
        vs = vars === nothing ? default_variables(n) : Symbol[Symbol(v) for v in vars]
        for t in ts, v in Iterators.flatten((t.exponents, t.denominator))
            length(v) == n || throw(DimensionMismatch("exponent vector $v in $n variables"))
        end
        return new{C}(vs, _combine(ts))
    end
end

RationalGeneratingFunction(terms::AbstractVector{RationalTerm{C}}; vars = nothing) where {C} =
    RationalGeneratingFunction{C}(terms; vars)
RationalGeneratingFunction{C}(n::Integer) where {C} = RationalGeneratingFunction{C}(RationalTerm{C}[]; vars = default_variables(n))
RationalGeneratingFunction(n::Integer) = RationalGeneratingFunction{Int}(n)
function RationalGeneratingFunction(monomials::AbstractDict; vars = nothing)
    C = valtype(monomials)
    isempty(monomials) && return RationalGeneratingFunction{C}(vars === nothing ? 0 : length(vars))
    t = RationalTerm{C}(collect(keys(monomials)), collect(values(monomials)), Vector{Int}[])
    return RationalGeneratingFunction{C}([t]; vars)
end

_convert_term(::Type{C}, t::RationalTerm{C}) where {C} = t
_convert_term(::Type{C}, t::RationalTerm) where {C} = RationalTerm{C}(t.exponents, t.coefficients, t.denominator)

"the default variable names x1, …, xn (those of Polyhedral Omega's output)"
default_variables(n::Integer) = [Symbol("x", i) for i in 1:n]

function _nvars_of(ts)
    for t in ts, v in Iterators.flatten((t.exponents, t.denominator))
        return length(v)
    end
    return 0
end

_iszero_coeff(c) = c == 0

# merge terms with the same denominator multiset, add equal monomials, drop zeros
function _combine(ts::Vector{RationalTerm{C}}) where {C}
    keys_ = Vector{Vector{Int}}[]
    index = Dict{Vector{Vector{Int}},Int}()
    out_ex = Vector{Vector{Vector{Int}}}()
    out_co = Vector{Vector{C}}()
    out_den = Vector{Vector{Vector{Int}}}()
    for t in ts
        key = sort(t.denominator)
        k = get(index, key, 0)
        if k == 0
            push!(keys_, key); push!(out_ex, Vector{Int}[]); push!(out_co, C[]); push!(out_den, t.denominator)
            k = index[key] = length(keys_)
        end
        for (a, c) in zip(t.exponents, t.coefficients)
            i = findfirst(==(a), out_ex[k])
            if i === nothing
                push!(out_ex[k], a); push!(out_co[k], c)
            else
                out_co[k][i] = out_co[k][i] + c
            end
        end
    end
    res = RationalTerm{C}[]
    for k in eachindex(keys_)
        keep = [!_iszero_coeff(c) for c in out_co[k]]
        any(keep) || continue
        push!(res, RationalTerm{C}(out_ex[k][keep], out_co[k][keep], out_den[k]))
    end
    return res
end

nvars(f::RationalGeneratingFunction) = length(f.vars)
"the number of terms (distinct denominators) of `f`"
nterms(f::RationalGeneratingFunction) = length(f.terms)
Base.iszero(f::RationalGeneratingFunction) = isempty(f.terms)
Base.zero(f::RationalGeneratingFunction{C}) where {C} = RationalGeneratingFunction{C}(RationalTerm{C}[]; vars = f.vars)
Base.one(f::RationalGeneratingFunction{C}) where {C} =
    RationalGeneratingFunction{C}([RationalTerm{C}([zeros(Int, nvars(f))], [one(C)], Vector{Int}[])]; vars = f.vars)
Base.eltype(::Type{RationalGeneratingFunction{C}}) where {C} = C

# a canonical form for ==, hash: denominator multiset => (monomial => coefficient)
_canonical(f::RationalGeneratingFunction) =
    Dict(sort(t.denominator) => Dict(zip(t.exponents, t.coefficients)) for t in f.terms)

Base.:(==)(f::RationalGeneratingFunction, g::RationalGeneratingFunction) =
    f.vars == g.vars && _canonical(f) == _canonical(g)
Base.hash(f::RationalGeneratingFunction, h::UInt) = hash(f.vars, hash(_canonical(f), h))

# =============================================================================================
# Arithmetic
# =============================================================================================

function _check_vars(f::RationalGeneratingFunction, g::RationalGeneratingFunction)
    f.vars == g.vars || throw(ArgumentError("generating functions in different variables: $(f.vars), $(g.vars)"))
end

function Base.:+(f::RationalGeneratingFunction{C}, g::RationalGeneratingFunction{D}) where {C,D}
    _check_vars(f, g)
    E = promote_type(C, D)
    return RationalGeneratingFunction{E}(vcat(RationalTerm{E}[_convert_term(E, t) for t in f.terms],
                                             RationalTerm{E}[_convert_term(E, t) for t in g.terms]); vars = f.vars)
end
Base.:-(f::RationalGeneratingFunction{C}) where {C} =
    RationalGeneratingFunction{C}([RationalTerm{C}(t.exponents, -t.coefficients, t.denominator) for t in f.terms]; vars = f.vars)
Base.:-(f::RationalGeneratingFunction, g::RationalGeneratingFunction) = f + (-g)

function Base.:*(c, f::RationalGeneratingFunction{C}) where {C}
    E = promote_type(typeof(c), C)
    return RationalGeneratingFunction{E}([RationalTerm{E}(t.exponents, E[c * x for x in t.coefficients], t.denominator)
                                          for t in f.terms]; vars = f.vars)
end
Base.:*(f::RationalGeneratingFunction, c) = c * f
Base.:*(c::RationalGeneratingFunction, f::RationalGeneratingFunction) = _mul(c, f)

function _mul(f::RationalGeneratingFunction{C}, g::RationalGeneratingFunction{D}) where {C,D}
    _check_vars(f, g)
    E = promote_type(C, D)
    ts = RationalTerm{E}[]
    for s in f.terms, t in g.terms
        ex = Vector{Int}[]; co = E[]
        for (a, c) in zip(s.exponents, s.coefficients), (b, d) in zip(t.exponents, t.coefficients)
            push!(ex, a + b); push!(co, c * d)
        end
        push!(ts, RationalTerm{E}(ex, co, vcat(s.denominator, t.denominator)))
    end
    return RationalGeneratingFunction{E}(ts; vars = f.vars)
end

Base.sum(fs::AbstractVector{<:RationalGeneratingFunction}) = reduce(+, fs)

# =============================================================================================
# Exact evaluation
# =============================================================================================

# points with integer entries are evaluated over the rationals
_exact_entry(x::Integer) = Rational{BigInt}(x)
_exact_entry(x::Rational) = Rational{BigInt}(x)
_exact_entry(x) = x

function _monomial(x::AbstractVector, a::AbstractVector{Int})
    r = one(x[1])
    for j in eachindex(a)
        a[j] == 0 && continue
        a[j] < 0 && iszero(x[j]) &&
            throw(DomainError(x, "x$(j) = 0 with the negative exponent $(a[j])"))
        r *= x[j]^a[j]
    end
    return r
end

"""
    has_pole(f, pt) -> Bool

Whether a denominator factor of a term of `f` vanishes at `pt` (then `evaluate` takes the
limit; the sum itself may still be regular there, as at `pt = 1` for a polytope).
"""
has_pole(f::RationalGeneratingFunction, pt::AbstractVector) =
    (x = _exact_entry.(pt); any(t -> any(b -> isone(_monomial(x, b)), t.denominator), f.terms))

"""
    evaluate(f::RationalGeneratingFunction, pt)
    f(pt), f(x1, …, xn)

The exact value of `f` at the point `pt` (integers and rationals are evaluated in
`Rational{BigInt}`; Nemo `QQ` elements stay in Nemo). If a denominator factor of some term
vanishes at `pt` (`has_pole`), the value is the limit along the curve
`x_j = pt_j e^{λ_j s}`, `s → 0`, for a generic integer vector `λ`: the constant coefficient of
the sum of the Laurent expansions of the terms in `s` (exact, with the Bernoulli-type series of
`1/(1 − q e^{μ s})`). When the sum has a pole at `pt` (a negative-order coefficient does not
cancel) a `DomainError` is thrown. A zero coordinate with a negative exponent is a
`DomainError` too.
"""
function evaluate(f::RationalGeneratingFunction, pt::AbstractVector)
    length(pt) == nvars(f) || throw(DimensionMismatch("point of length $(length(pt)) for $(nvars(f)) variables"))
    iszero(f) && return 0
    x = [_exact_entry(p) for p in pt]
    has_pole(f, x) && return _evaluate_limit(f, x)
    total = nothing
    for t in f.terms
        num = sum(c * _monomial(x, a) for (a, c) in zip(t.exponents, t.coefficients))
        den = isempty(t.denominator) ? one(x[1]) : prod(1 - _monomial(x, b) for b in t.denominator)
        v = num / den
        total = total === nothing ? v : total + v
    end
    return total
end
(f::RationalGeneratingFunction)(pt::AbstractVector) = evaluate(f, pt)
(f::RationalGeneratingFunction)(xs::Number...) = evaluate(f, collect(xs))

# --- the limit at a pole, by Laurent expansion in s (x_j = pt_j e^{λ_j s}) -------------------

# power series are coefficient vectors [s^0, s^1, …] truncated to length N
function _series_mul(a::Vector{F}, b::Vector{F}, N::Int) where {F}
    r = [zero(a[1]) for _ in 1:N]
    for i in 1:min(N, length(a)), j in 1:min(N - i + 1, length(b))
        r[i+j-1] += a[i] * b[j]
    end
    return r
end
function _series_inv(a::Vector{F}, N::Int) where {F}
    iszero(a[1]) && throw(DomainError(a, "series with zero constant term"))
    r = [zero(a[1]) for _ in 1:N]
    r[1] = inv(a[1])
    for k in 2:N
        s = zero(a[1])
        for i in 2:min(k, length(a))
            s += a[i] * r[k-i+1]
        end
        r[k] = -s * r[1]
    end
    return r
end
# e^{μ s} * q, truncated (μ an integer, q, one in the field)
_exp_series(q, μ::Integer, N::Int) = [q * (one(q) * big(μ)^n) / (one(q) * factorial(big(n))) for n in 0:N-1]

# a generic λ: ⟨λ, b⟩ ≠ 0 for every denominator vector b of a factor with a pole
function _generic_direction(n::Int, polevecs)
    isempty(polevecs) && return ones(Int, n)
    seed = UInt64(0x9E3779B97F4A7C15)
    for attempt in 1:1000
        λ = Vector{Int}(undef, n)
        for j in 1:n
            seed = seed * 0x5851F42D4C957F2D + 0x14057B7EF767814F
            λ[j] = Int((seed >> 33) % 2001) - 1000
        end
        all(b -> sum(λ .* b) != 0, polevecs) && return λ
    end
    error("no generic direction found")
end

function _evaluate_limit(f::RationalGeneratingFunction, x::AbstractVector)
    o = one(x[1])
    polevecs = [b for t in f.terms for b in t.denominator if isone(_monomial(x, b))]
    λ = _generic_direction(length(x), polevecs)
    K = maximum(t -> count(b -> isone(_monomial(x, b)), t.denominator), f.terms)
    total = Dict{Int,Any}()          # order in s => coefficient
    for t in f.terms
        k = 0                        # pole order of this term
        series = [o]
        N = K + 1
        for b in t.denominator
            q = _monomial(x, b)
            μ = sum(λ .* b)
            if isone(q)
                # 1 - e^{μs} = s * g(s), g = -Σ_{n≥0} μ^{n+1} s^n / (n+1)!
                g = [-(o * big(μ)^(n + 1)) / (o * factorial(big(n + 1))) for n in 0:N-1]
                series = _series_mul(series, _series_inv(g, N), N)
                k += 1
            else
                h = -_exp_series(q, μ, N); h[1] += o
                series = _series_mul(series, _series_inv(h, N), N)
            end
        end
        for (a, c) in zip(t.exponents, t.coefficients)
            s = _series_mul(series, _exp_series(_monomial(x, a), sum(λ .* a), N), N)
            # the term is s^{-k} * s(s): order m - k for the coefficient s^m
            for m in 0:k
                v = c * s[m+1]
                total[m-k] = haskey(total, m - k) ? total[m-k] + v : v
            end
        end
    end
    for (ord, v) in total
        ord < 0 && !(v == 0) && throw(DomainError(x, "the generating function has a pole at this point"))
    end
    return get(total, 0, zero(o))
end

# count_lattice_points(f::RationalGeneratingFunction) (the value at 1) is a function of
# alcyon.Geometry since the concept-placement pass (src/Geometry/lattice_points.jl, next to
# count_lattice_points(P::Polytope)); alcyon.Algebra.count_lattice_points is a deprecated binding
# (src/alcyon.jl).

"""
    common_denominator(f::RationalGeneratingFunction) -> Vector{Vector{Int}}

The vectors `b` of a common denominator `Π_b (1 − x^b)` of the terms of `f`: the union of the
denominators of the terms as multisets (each vector with its largest multiplicity in a term).
`f` times it is a Laurent polynomial, e.g. the argument `Q` of the sparse interpolation
(`Polynomials.generating_monomials`). (concept-placement pass, 2026: replaces the hard-coded
common denominator of GFPolyhedraArithmetic's SolidPartitionsOnCube script)
"""
function common_denominator(f::RationalGeneratingFunction)
    mult = Dict{Vector{Int},Int}()
    order = Vector{Int}[]
    for t in f.terms
        c = Dict{Vector{Int},Int}()
        for b in t.denominator
            c[b] = get(c, b, 0) + 1
        end
        for (b, k) in c
            haskey(mult, b) || push!(order, b)
            mult[b] = max(get(mult, b, 0), k)
        end
    end
    return reduce(vcat, [fill(b, mult[b]) for b in order]; init = Vector{Int}[])
end

# =============================================================================================
# Conversions
# =============================================================================================

_to_QQ(c::Union{Integer,Rational}) = AbstractAlgebra.QQ(c)
_to_QQ(c) = AbstractAlgebra.QQ(Rational{BigInt}(convert(Number, c)))
_to_QQ(c::Nemo.QQFieldElem) = AbstractAlgebra.QQ(Rational{BigInt}(c))
_to_QQ(c::Nemo.ZZRingElem) = AbstractAlgebra.QQ(BigInt(c))

"""
    to_fraction(f; ring = nothing)

`f` as an element of the fraction field of `QQ[vars]` (AbstractAlgebra; the polynomial ring
`AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, string.(f.vars))`, which AbstractAlgebra
caches), the `output = :fraction` of Polyhedral Omega (`alcyon.LinearAlgebra.solve`). Negative
exponents are written as fractions `x^(a+) // x^(a-)`. The coefficients must be numbers
(`Symbolic` values with a numeric value are converted).
"""
function to_fraction(f::RationalGeneratingFunction; ring = nothing)
    S, X = ring === nothing ? AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, string.(f.vars)) :
                              (ring, AbstractAlgebra.gens(ring))
    function mono(z)
        pos = one(S); neg = one(S)
        for i in eachindex(z)
            if z[i] >= 0
                pos *= X[i]^z[i]
            else
                neg *= X[i]^(-z[i])
            end
        end
        return pos // neg
    end
    res = zero(S) // one(S)
    for t in f.terms
        num = zero(S) // one(S)
        for (a, c) in zip(t.exponents, t.coefficients)
            num += _to_QQ(c) * mono(a)
        end
        den = one(S) // one(S)
        for b in t.denominator
            den *= (1 - mono(b))
        end
        res += num // den
    end
    return res
end

"""
    to_expression(f, X)

`f` built in the given variables `X` (e.g. Symbolics.jl variables, or AbstractAlgebra
fractions) with `+`, `*`, `^` and `/`: `Σ_terms (Σ_i c_i X^{a_i}) / Π_j (1 − X^{b_j})`, as
the Symbolics.jl version of Polyhedral Omega built it (coefficients ±1 are not written).
"""
function to_expression(f::RationalGeneratingFunction, X)
    length(X) >= nvars(f) || throw(DimensionMismatch("$(length(X)) variables for $(nvars(f))"))
    function mono(z)
        tmp = 1
        for i in eachindex(z)
            tmp = tmp * (X[i]^z[i])
        end
        return tmp
    end
    res = 0
    for t in f.terms
        num = 0
        for (a, c) in zip(t.exponents, t.coefficients)
            num += c == 1 ? mono(a) : c == -1 ? -mono(a) : c * mono(a)
        end
        den = 1
        for b in t.denominator
            den *= (1 - mono(b))
        end
        res += num / den
    end
    return res
end

# --- a callable expression in Symbolics.jl variables -----------------------------------------
# from packages/LinearAlgebra/POGASymbolic/CallableRationalFunction.jl (concept-placement pass,
# 2026: it is a rational-function type; the Symbolics.jl version was merged into the one
# Polyhedral Omega, whose `output = :symbolics` returns it), original author İsmail Tapan, the
# Symbolics.jl version of his Polyhedral Omega implementation (github.com/ismltpn/POGA, branch
# `symbolic.jl`), src/CallableRationalFunction.jl. Consolidation step 4: a thin
# wrapper of a RationalGeneratingFunction: CallableRationalFunction(gf, x) is its Symbolics
# expression (`to_expression`) in the variables x; `gf` keeps the exact generating function
# (or `nothing` when the wrapper was built from an expression).

"""
    CallableRationalFunction(gf::RationalGeneratingFunction, variables)
    CallableRationalFunction(expr::Num, variables)

A Symbolics.jl rational function `expr` in `variables` that can be called with values,
`p(x1, x2, ...)` (İsmail Tapan). Built from an exact
[`RationalGeneratingFunction`](@ref) it is the conversion `to_expression(gf, variables)` and
keeps `gf` (`RationalGeneratingFunction(p)` returns it). Polyhedral Omega returns one with
`output = :symbolics` (`alcyon.LinearAlgebra.solve`).
"""
struct CallableRationalFunction
    expr::Symbolics.Num
    variables::Vector
    gf::Union{Nothing,RationalGeneratingFunction}
end
CallableRationalFunction(expr, variables) = CallableRationalFunction(expr, collect(variables), nothing)
CallableRationalFunction(gf::RationalGeneratingFunction, variables) =
    CallableRationalFunction(Symbolics.Num(to_expression(gf, variables)), collect(variables), gf)

"""
    RationalGeneratingFunction(p::CallableRationalFunction)

The exact generating function a CallableRationalFunction was built from (consolidation
step 4).
"""
function RationalGeneratingFunction(p::CallableRationalFunction)
    p.gf === nothing && throw(ArgumentError("this CallableRationalFunction was built from an expression"))
    return p.gf
end

function (p::CallableRationalFunction)(x...)
    vars = Dict()
    for (i, var) in enumerate(p.variables)
        if i <= length(x)
            vars[var] = x[i]
        end
    end
    return Symbolics.substitute(p.expr, vars)
end

# --- strings --------------------------------------------------------------------------------

# from GFPolyhedraArithmetic (Betsani and Zafeirakis Zafeirakopoulos),
# Code/becnhmarks/methods/BoT.jl: monomial_str, join_signed, show(::RatTerm); generalized to any coefficient and variable names
function _monomial_str(c, e::AbstractVector{Int}, var)
    atoms = String[]
    for j in eachindex(e)
        e[j] == 0 && continue
        push!(atoms, e[j] == 1 ? var(j) : e[j] > 0 ? "$(var(j))^$(e[j])" : "$(var(j))^($(e[j]))")
    end
    mono = join(atoms, "*")
    c == 1 && return isempty(atoms) ? "1" : mono
    cs = _coeff_str(c)
    return isempty(atoms) ? cs : cs * "*" * mono
end
_coeff_str(c) = (s = string(c); (startswith(s, "-") || occursin(r"[+\-*/ ]", s[2:end])) ? "($s)" : s)
_coeff_str(c::Rational) = isinteger(c) ? _coeff_str(numerator(c)) : "(" * string(numerator(c)) * "/" * string(denominator(c)) * ")"

function _term_str(t::RationalTerm, var)
    nums = [_monomial_str(c, a, var) for (a, c) in zip(t.exponents, t.coefficients)]
    numstr = length(nums) == 1 ? nums[1] : "(" * join(nums, "+") * ")"
    isempty(t.denominator) && return numstr
    denstr = join(["(1-" * _monomial_str(1, b, var) * ")" for b in t.denominator], "*")
    return numstr * "/(" * denstr * ")"
end

# latte_string(f) (LattE's `.rat` syntax) is in src/Combinatorics/latte.jl since the
# concept-placement pass, next to the LattE parser; it uses `_term_str` above.

function Base.show(io::IO, f::RationalGeneratingFunction)
    if iszero(f)
        print(io, "0")
    else
        print(io, join([_term_str(t, j -> string(f.vars[j])) for t in f.terms], " + "))
    end
end
function Base.show(io::IO, ::MIME"text/plain", f::RationalGeneratingFunction{C}) where {C}
    println(io, "RationalGeneratingFunction{$C} in ", join(f.vars, ", "), " with ", nterms(f), " term(s):")
    print(io, "  ", f)
end
Base.show(io::IO, t::RationalTerm) = print(io, _term_str(t, j -> "x$j"))

# the format of ComputeRationalFunctionStr of İsmail Tapan's Polyhedral Omega implementation
# (github.com/ismltpn/POGA), which printed the stored (rational) entries of the rays,
# `x1^(1//1)`; this prints integers, `x1^(1)` (an equivalent string).
"""
    expression_string(f)

`f` as a fully parenthesized expression string, every exponent written: for each term
`(num)/(den)` with the monomials written `(x1^(a1) * x2^(a2))` and the factors
`(1 - (x1^(b1) * …))`; a term whose coefficients are all -1 is written `-((num)/(den))`, other
coefficients c ≠ 1 as `c*` before the monomial. Terms are joined with ` + `; the zero function
is `"0"`. The `output = :string` of Polyhedral Omega (`alcyon.LinearAlgebra.solve`).
"""
function expression_string(f::RationalGeneratingFunction)
    iszero(f) && return "0"
    function mono(z)
        tmp = ""
        for i in eachindex(z)
            if length(tmp) > 0
                tmp = tmp * " * " * "$(f.vars[i])^($(z[i]))"
            else
                tmp = "$(f.vars[i])^($(z[i]))"
            end
        end
        return "(" * tmp * ")"
    end
    strs = String[]
    for t in f.terms
        neg = all(c -> c == -1, t.coefficients)
        num = join([(neg || c == 1) ? mono(a) : "$(_coeff_str(c))*" * mono(a)
                    for (a, c) in zip(t.exponents, t.coefficients)], " + ")
        den = join(["(1 - $(mono(b)))" for b in t.denominator], " * ")
        res = isempty(t.denominator) ? "(" * num * ")" : "(" * num * ")/(" * den * ")"
        push!(strs, neg ? "-(" * res * ")" : res)
    end
    return join(strs, " + ")
end

# --- from alcyon's polynomials --------------------------------------------------------------

function RationalGeneratingFunction(p::Polynomials.MultivariatePolynomial; vars = Polynomials.vars(p))
    vs = Symbol[Symbol(v) for v in vars]
    pv = Polynomials.vars(p)
    issubset(pv, vs) || throw(ArgumentError("the polynomial has variables $(setdiff(pv, vs)) not in $vs"))
    d = Dict{Vector{Int},Rational{BigInt}}()
    for (c, e) in zip(AbstractAlgebra.coefficients(p.p), AbstractAlgebra.exponent_vectors(p.p))
        sy = AbstractAlgebra.symbols(AbstractAlgebra.parent(p.p))
        a = zeros(Int, length(vs))
        for (k, s) in enumerate(sy)
            e[k] == 0 && continue
            a[findfirst(==(s), vs)] = e[k]
        end
        d[a] = get(d, a, 0) + Rational{BigInt}(c)
    end
    return RationalGeneratingFunction(d; vars = vs)
end
