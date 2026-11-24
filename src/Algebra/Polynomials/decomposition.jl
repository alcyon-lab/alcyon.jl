# Functional decomposition f = g ∘ h: of (multivariate) Laurent polynomials, with g a univariate
# polynomial, and of univariate symbolic polynomials (exponents in the parameters). Part of
# alcyon.Algebra.Polynomials, its second loading stage (after symbolic_factorization.jl).
# Author: Zafeirakis Zafeirakopoulos (2026), implementing
#  - S. M. Watt, "Algorithms for the Functional Decomposition of Laurent Polynomials" (2009):
#    f = g ∘ h with g ∈ K[Y] of degree r, h a Laurent polynomial with h_0 = 0; the leading and the
#    trailing coefficients of f give h (a triangular system, as in Kozen and Landau's polynomial
#    decomposition, 1989), multivariate by a weight vector that isolates the constant term
#    (homogeneous components instead of monomials); M. Zieve's results on the decompositions of
#    Laurent polynomials (arXiv:0710.1902) justify g ∈ K[Y];
#  - S. M. Watt, "Functional Decomposition of Symbolic Polynomials" (ICCSA 2008), Algorithm 1:
#    the monomial inner factor from the exponents, otherwise the substitution X ↦ X^L and the
#    powers X^(n^i) as new variables reduce the problem to a multivariate Laurent decomposition.

# ---------------------------------------------------------------------------------------------
# Laurent polynomials as Dict(exponent vector => rational)

function _lterms(p::SparsePolynomial)
    d = Dict{Vector{Int},Rational{BigInt}}()
    for (c, e) in p.terms
        v = _numeric_or_nothing(c)
        v === nothing && throw(ArgumentError("symbolic coefficients in a decomposition"))
        ex = Int[]
        for k in e
            n = _numeric_or_nothing(k)
            (n === nothing || !isinteger(n)) && throw(ArgumentError("internal: a non-integer exponent"))
            push!(ex, Int(n))
        end
        d[ex] = get(d, ex, zero(Rational{BigInt})) + v
    end
    return filter!(kv -> !iszero(kv.second), d)
end
_lpoly(vars, d::Dict{Vector{Int},Rational{BigInt}}) =
    SparsePolynomial{_Algebra.QQ,_Algebra.ZZ,Multivariate}(collect(Symbol, vars), [c => e for (e, c) in d])
_lterms_l(p::SparsePolynomial) = _lterms(p)

_grade(e, w) = sum(e .* w)
function _component(p::SparsePolynomial, w, d)
    return SparsePolynomial{_Algebra.QQ,_Algebra.ZZ,Multivariate}(p.vars, [c => e for (c, e) in p.terms if _grade(_ints(e), w) == d])
end
_ints(e) = Int[Int(_numeric(k)) for k in e]
_grades(p::SparsePolynomial, w) = [_grade(_ints(e), w) for (_, e) in p.terms]

# the r-th root of a homogeneous Laurent polynomial up to a constant: F = c · H^r, or nothing
function _rth_root(F::SparsePolynomial, r::Int)
    vars = F.vars
    l, names, nemo = _lift_all([F])
    P, shift = nemo[1]
    Fa = Nemo.factor(P.p)
    c = Rational{BigInt}(_tojulia(AA.constant_coefficient(AA.unit(Fa))))
    mono = Dict{Symbol,BigInt}(n => k for (n, k) in shift)
    H = MultivariatePolynomial(1)
    for (f, k) in Fa
        AA.is_constant(f) && continue
        fm = MultivariatePolynomial(f)
        if length(AA.terms(f)) == 1
            for (_, e) in _nemo_terms(fm), (n, a) in e
                mono[n] = get(mono, n, big(0)) + a * k
            end
            continue
        end
        k % r == 0 || return nothing
        H *= fm^(k ÷ r)
    end
    all(v -> v % r == 0, values(mono)) || return nothing
    Hs = _back(SparsePolynomial{_Algebra.QQ,_Algebra.ZZ,Multivariate}, vars, l, H,
               Dict{Symbol,BigInt}(n => k ÷ r for (n, k) in mono))
    return c, Hs
end

# rational r-th roots of q
function _rational_roots(q::Rational{BigInt}, r::Int)
    iszero(q) && return Rational{BigInt}[0]
    roots = Rational{BigInt}[]
    q < 0 && iseven(r) && return roots
    a = abs(q)
    num, den = _iroot(numerator(a), r), _iroot(denominator(a), r)
    (num === nothing || den === nothing) && return roots
    s = num // den
    q < 0 ? push!(roots, -s) : (iseven(r) ? append!(roots, [s, -s]) : push!(roots, s))
    return roots
end
function _iroot(n::BigInt, r::Int)
    n == 0 && return big(0)
    x = BigInt(round(BigFloat(n)^(1 / r)))
    for y in (x - 1, x, x + 1)
        y >= 0 && y^r == n && return y
    end
    return nothing
end

# one side of h from the extreme graded components of f (sgn = 1: positive degrees from the top,
# -1: negative degrees from the bottom), given its extreme component H (of grade sgn·s)
function _one_side(f, gr, H, w, r, s, sgn)
    p = H
    while true
        R = f * (1 // gr) - p^r
        iszero(R) && return p
        gs = _grades(R, w)
        d = sgn > 0 ? maximum(gs) : minimum(gs)
        (sgn > 0 ? d <= (r - 1) * s : d >= -(r - 1) * s) && return p
        Rd = _component(R, w, d)
        hk = try
            divide_exact(Rd, r * H^(r - 1))
        catch err
            err isa ArgumentError || rethrow()
            return nothing
        end
        p = p + hk
    end
end

# g from f and h (h_0 = 0): the coefficients g_r, ..., g_0 from the extreme grades
function _outer(f, h, w, r)
    gs = _grades(h, w)
    up = maximum(gs) > 0
    s = up ? maximum(gs) : -minimum(gs)
    Hext = _component(h, w, up ? s : -s)
    R = f
    g = zeros(Rational{BigInt}, r + 1)
    for i in r:-1:1
        target = _component(R, w, up ? i * s : -i * s)
        if !iszero(target)
            lead = Hext^i
            (c1, e1) = lead.terms[1]
            j = findfirst(t -> t.second == e1, target.terms)
            j === nothing && return nothing
            g[i+1] = target.terms[j].first // c1
            g[i+1] * lead == target || return nothing
        end
        R = R - g[i+1] * h^i
    end
    all(isempty(_ints(e)) || all(iszero, _ints(e)) for (_, e) in R.terms) || return nothing
    g[1] = isempty(R.terms) ? zero(Rational{BigInt}) : R.terms[1].first
    return g
end

"""
    laurent_decompose(f::SparsePolynomial, r::Int) -> (g, h) or nothing

A functional decomposition `f = g ∘ h` of the (multivariate) Laurent polynomial `f` (integer
exponents, rational coefficients) with `g` a univariate polynomial of degree `r` (the vector of
its coefficients `g_0, …, g_r`) and `h` a Laurent polynomial without constant term, if one
exists: Watt's algorithm [DBLP:conf/mkm/Watt09](@cite). A weight vector isolates the constant
term (multivariate case, homogeneous components instead of monomials); the positive-degree part
of `h` comes from the leading components of `f`, the negative-degree part from the trailing ones
(triangular systems as in Kozen and Landau's polynomial decomposition
[DBLP:journals/jsc/KozenL89](@cite)), trying the rational `r`-th roots for the trailing
coefficient (the two-ended algorithm); `g` from the extreme grades; the result is verified.
That `g` can be taken to be a polynomial is Zieve's [arXiv:0710.1902](@cite).
"""
function laurent_decompose(f::SparsePolynomial, r::Int)
    cite("DBLP:conf/mkm/Watt09")          # Laurent polynomial decomposition
    cite("DBLP:journals/jsc/KozenL89")    # the triangular system of the polynomial case
    cite("arXiv:0710.1902")               # Zieve: decompositions of Laurent polynomials
    r >= 2 || throw(ArgumentError("the outer degree must be at least 2"))
    vars = f.vars
    F = _lpoly(vars, _lterms(f))
    iszero(F) && return nothing
    # a weight vector isolating the constant term: balanced base-B digits
    B = 2 * maximum((maximum(abs, _ints(e); init = 0) for (_, e) in F.terms); init = 0) + 1
    w = [B^(i - 1) for i in eachindex(vars)]
    gs = _grades(F, w)
    top, bot = maximum(gs), minimum(gs)
    s = top > 0 ? top ÷ r : 0
    t = bot < 0 ? -bot ÷ r : 0
    (top > 0 && top % r != 0) && return nothing
    (bot < 0 && (-bot) % r != 0) && return nothing
    s == 0 && t == 0 && return nothing
    zeroF = SparsePolynomial{_Algebra.QQ,_Algebra.ZZ,Multivariate}(vars, Pair{Rational{BigInt},Vector{Int}}[])
    candidates = Tuple{Any,Any}[]
    if s > 0
        root = _rth_root(_component(F, w, top), r)
        root === nothing && return nothing
        gr, Hs = root
        hp = _one_side(F, gr, Hs, w, r, s, 1)
        hp === nothing && return nothing
        if t > 0
            root2 = _rth_root(_component(F, w, bot), r)
            root2 === nothing && return nothing
            c2, V = root2
            for τ in _rational_roots(c2 // gr, r)
                hm = _one_side(F, gr, τ * V, w, r, t, -1)
                hm === nothing || push!(candidates, (gr, hp + hm))
            end
        else
            push!(candidates, (gr, hp))
        end
    else
        root2 = _rth_root(_component(F, w, bot), r)
        root2 === nothing && return nothing
        gr, V = root2
        hm = _one_side(F, gr, V, w, r, t, -1)
        hm === nothing || push!(candidates, (gr, hm))
    end
    for (_, h) in candidates
        g = _outer(F, h, w, r)
        g === nothing && continue
        compose_coeffs(g, h) == F && return (g, h)
    end
    return nothing
end

# Σ g_i h^i
compose_coeffs(g::AbstractVector, h::SparsePolynomial) =
    sum((g[i] * h^(i - 1) for i in eachindex(g)); init = zero(h))

# ---------------------------------------------------------------------------------------------
# Symbolic polynomials (Watt, Algorithm 1)

# the exponent polynomials of a univariate symbolic polynomial
_exps(f::SparsePolynomial) = [polynomial_form(e[1]) for (_, e) in f.terms]

# a polynomial form as an alcyon polynomial in the parameters, and back
function _pf_to_mpoly(x::Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}})
    p = MultivariatePolynomial(0)
    for (m, c) in x
        term = MultivariatePolynomial(c)
        for (s, k) in m
            term *= polyvar(s)^k
        end
        p += term
    end
    return p
end
function _mpoly_to_pf(p::MultivariatePolynomial)
    sv = collect(Symbol, AA.symbols(parent(p.p)))
    out = Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}()
    for (c, e) in zip(AA.coefficients(p.p), AA.exponent_vectors(p.p))
        m = sort!([sv[i] => k for (i, k) in enumerate(e) if k > 0]; by = first)
        out[m] = Rational{BigInt}(_tojulia(c))
    end
    return out
end

# the monomial inner factor X^m (Watt, Step 1): m the largest exponent polynomial such that all
# e_i / m are integer-valued; nothing when m = ±1
function _monomial_inner(es)
    nz = [e for e in es if !isempty(e)]
    isempty(nz) && return nothing
    q = reduce(gcd, (_pf_to_mpoly(e) for e in nz))
    qf = _mpoly_to_pf(q)
    # the primitive part: integer coefficients with gcd 1
    L = reduce(lcm, (denominator(c) for c in values(qf)); init = big(1))
    G = reduce(gcd, (numerator(c * L) for c in values(qf)); init = big(0))
    qf = Arithmetic._pscale(qf, L // G)
    ratios = [_mpoly_to_pf(divide_exact(_pf_to_mpoly(e), _pf_to_mpoly(qf))) for e in nz]
    cs = vcat([collect(values(binomial_basis(r))) for r in ratios]...)
    num = reduce(gcd, (numerator(c) for c in cs); init = big(0))
    den = reduce(lcm, (denominator(c) for c in cs); init = big(1))
    m = Arithmetic._pscale(qf, num // den)
    Arithmetic.is_integer_valued(m) || return nothing
    (Arithmetic._pisconstant(m) && abs(Arithmetic._pconstant_value(m)) == 1) && return nothing
    return m
end

"""
    decompose(f::SparsePolynomial) -> (g, h) or nothing

A functional decomposition `f = g ∘ h` with `g`, `h` not linear (`c₁X + c₀`), of

* a univariate symbolic polynomial `f` (exponents integer-valued polynomials in parameters,
  e.g. `AffineSymbolic{ZZ}` or `Symbolic{ZZ}` exponents): Watt's Algorithm 1
  [DBLP:conf/iccsa/Watt08](@cite). Either `h = X^m` is a monomial (`m` from the gcd and the
  fixed divisors of the exponents; `g` then has the exponents `e_i / m`), or `g` is an ordinary
  polynomial: with `X ↦ X^L` (clearing the denominators of the exponents) and the powers
  `X^(n^i)` as new variables `f` becomes a multivariate Laurent polynomial, decomposed by
  [`laurent_decompose`](@ref) for the outer degrees `r` from the largest divisor down, and `h` is
  mapped back; if none is found, again with `L = (d!)^p`. (Watt tries the monomial case first;
  here it is tried last, so that a non-monomial inner factor is found when there is one.) E.g.
  `2X^(n^2+n) - 4X^(n^2) + 2X^(n^2-n) + 1 = (2Y^2 + 1) ∘ (X^((n^2+n)/2) - X^((n^2-n)/2))` once
  the monomial factor is taken out;
* a Laurent polynomial (integer exponents, possibly multivariate; then `g` is univariate in `Y`):
  [`laurent_decompose`](@ref) for the divisors `r` of the extreme weighted degrees.

`g` is a polynomial in the variable of `f` (in `Y` for a multivariate `f`), `h` of the type of
`f`; [`compose`](@ref)`(g, h) == f`. For a complete decomposition, see
[`complete_decomposition`](@ref).
"""
function decompose(f::SparsePolynomial{C,E,V}) where {C,E,V}
    cite("DBLP:conf/iccsa/Watt08")    # functional decomposition of symbolic polynomials
    X = _exponent_type(E)
    if length(f.vars) == 1 && any(e -> _numeric_or_nothing(e[1]) === nothing, (t.second for t in f.terms))
        return _decompose_symbolic(f)
    end
    # a Laurent polynomial (integer exponents)
    F = _lpoly(f.vars, _lterms(f))
    B = 2 * maximum((maximum(abs, _ints(e); init = 0) for (_, e) in F.terms); init = 0) + 1
    w = [B^(i - 1) for i in eachindex(f.vars)]
    gs = _grades(F, w)
    D = gcd(max(maximum(gs), 0), max(-minimum(gs), 0))
    for r in sort!([r for r in 2:D if D % r == 0]; rev = true)
        res = laurent_decompose(f, r)
        res === nothing && continue
        g, h = res
        _trivial(h) && continue
        return _as_outer(SparsePolynomial{C,E,V}, f, g),
               _common(f.vars, SparsePolynomial{C,E,V}, _convert_laurent(SparsePolynomial{C,E,V}, h))
    end
    return nothing
end

_trivial(h) = length(h.terms) == 1 && sum(abs, _ints(h.terms[1].second)) == 1

# g (coefficients) as a polynomial in the variable of f (or Y)
function _as_outer(::Type{<:SparsePolynomial{C,E,V}}, f, g::AbstractVector) where {C,E,V}
    v = length(f.vars) == 1 ? f.vars[1] : :Y
    X = _exponent_type(E)
    T = _coefficient_type(C)
    return SparsePolynomial{C,E,Univariate}([v], [convert(T, c) => X[_exponent_value(X, Arithmetic._pconst(i - 1))] for (i, c) in enumerate(g) if !iszero(c)])
end
function _convert_laurent(::Type{<:SparsePolynomial{C,E,V}}, h) where {C,E,V}
    X = _exponent_type(E)
    T = _coefficient_type(C)
    return SparsePolynomial{C,E,Multivariate}(h.vars, [convert(T, c) => X[_exponent_value(X, Arithmetic._pconst(_numeric(k))) for k in e] for (c, e) in h.terms])
end

function _decompose_symbolic(f::SparsePolynomial{C,E,V}) where {C,E,V}
    X = _exponent_type(E)
    v = f.vars[1]
    es = _exps(f)
    # Steps 2-6: g an ordinary polynomial; X -> X^L, the powers X^(monomial) as new variables
    params = sort!(unique!([s for e in es for (mm, _) in e for (s, _) in mm]))
    d = maximum((k for e in es for (mm, _) in e for (_, k) in mm); init = 0)
    L0 = reduce(lcm, (denominator(c) for e in es for c in values(e)); init = big(1))
    for L in unique([L0, lcm(L0, factorial(big(d))^length(params))])
        monos = sort!(unique!([mm for e in es for (mm, _) in e]); by = string)
        names = [Symbol("_", v, "__", isempty(mm) ? "1" : join(("$(s)$(k)" for (s, k) in mm), "_")) for mm in monos]
        lterms = Pair{Rational{BigInt},Vector{Int}}[]
        for ((c, _), e) in zip(f.terms, es)
            ex = [Int(numerator(get(e, mm, zero(Rational{BigInt})) * L)) for mm in monos]
            push!(lterms, Rational{BigInt}(_numeric(c)) => ex)
        end
        Fl = SparsePolynomial{_Algebra.QQ,_Algebra.ZZ,Multivariate}(names, lterms)
        res = decompose(Fl)
        res === nothing && continue
        g, hl = res
        # h: the exponent of a term of hl is Σ k_j mono_j / L
        hterms = Pair{Any,Vector{X}}[]
        ok = true
        for (c, e) in hl.terms
            x = Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}()
            for (k, n) in zip(_ints(e), hl.vars)
                j = findfirst(==(n), names)
                x = Arithmetic._padd(x, Arithmetic._pscale(Dict{Vector{Pair{Symbol,Int}},Rational{BigInt}}(monos[j] => one(Rational{BigInt})),
                                                           k // L))
            end
            Arithmetic.is_integer_valued(x) || (ok = false; break)
            push!(hterms, convert(_coefficient_type(C), c) => X[_exponent_value(X, x)])
        end
        ok || continue
        h = SparsePolynomial{C,E,V}([v], hterms)
        gg = SparsePolynomial{C,E,Univariate}([v], [convert(_coefficient_type(C), c) => X[_exponent_value(X, polynomial_form(e[1]))] for (c, e) in g.terms])
        compose(gg, h) == f && return gg, h
    end
    # Step 1 of Watt (tried last here, so that a non-monomial inner factor is preferred): a
    # monomial inner factor
    m = _monomial_inner(es)
    # (not trivial: g = c₁X + c₀ is excluded, i.e. all exponents of g in {0, 1})
    if m !== nothing && !all(e -> Arithmetic._pisconstant(e) && Arithmetic._pconstant_value(e) in (0, 1),
                             (_mpoly_to_pf(divide_exact(_pf_to_mpoly(x), _pf_to_mpoly(m))) for x in es))
        mval = _exponent_value(X, m)
        g = SparsePolynomial{C,E,V}([v], [c => X[_exponent_value(X, _mpoly_to_pf(divide_exact(_pf_to_mpoly(polynomial_form(e[1])), _pf_to_mpoly(m))))]
                    for (c, e) in f.terms])
        h = SparsePolynomial{C,E,V}([v], [one(_coefficient_type(C)) => X[mval]])
        return g, h
    end
    return nothing
end

"""
    compose(g::SparsePolynomial, h::SparsePolynomial) -> SparsePolynomial

`g ∘ h` for a univariate `g`: `Σ g_i h^i` when the exponents of `g` are integers (non-negative),
`Σ g_i X^(e_i · m)` when `h = X^m` is a monomial (symbolic exponents of `g`).
"""
function compose(g::SparsePolynomial, h::SparsePolynomial{C,E,V}) where {C,E,V}
    length(g.vars) == 1 || throw(ArgumentError("the outer polynomial must be univariate"))
    if length(h.terms) == 1 && isone(_numeric_or_nothing(h.terms[1].first) === nothing ? 0 : _numeric(h.terms[1].first)) &&
       length(h.vars) == 1
        mono = polynomial_form(h.terms[1].second[1])
        X = _exponent_type(E)
        return SparsePolynomial{C,E,V}(h.vars, [convert(_coefficient_type(C), c) =>
            X[_exponent_value(X, Arithmetic._pmul(polynomial_form(e[1]), mono))] for (c, e) in g.terms])
    end
    acc = zero(h)
    for (c, e) in g.terms
        k = _numeric_or_nothing(e[1])
        (k === nothing || k < 0 || !isinteger(k)) && throw(ArgumentError("composition with a symbolic exponent of the outer polynomial needs a monomial inner polynomial"))
        acc = acc + _numeric(c) * h^Int(k)
    end
    return acc
end

"""
    complete_decomposition(f::SparsePolynomial) -> Vector

A decomposition `f = g_1 ∘ ⋯ ∘ g_k` into polynomials that [`decompose`](@ref) does not
decompose further (Watt [DBLP:conf/iccsa/Watt08](@cite); [DBLP:conf/mkm/Watt09](@cite)).
"""
function complete_decomposition(f::SparsePolynomial)
    cite("DBLP:conf/iccsa/Watt08")
    res = decompose(f)
    res === nothing && return [f]
    g, h = res
    return vcat(complete_decomposition(g), complete_decomposition(h))
end
