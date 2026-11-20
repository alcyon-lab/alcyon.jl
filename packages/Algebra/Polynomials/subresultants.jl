# Sylvester matrices, subresultants and the Sylvester-Habicht sequence.
# Part of alcyon.Algebra.Polynomials.
# Authors and origin: the SLV port (Julia port of the Maple library SLV; original author not
# recorded in its source files; ported 2026 for alcyon):
#  - src/subres.jl (this file, moved with git mv): the PRS submodule (Maple subres.mpl:
#    PRS:-Var, PRS:-StHa, PRS:-display); PRS.per (sign permanences) is from the Milne port
#    (Zafeirakis Zafeirakopoulos), moved here from RootIsolation/milne.jl in the
#    reorganization by concept;
#  - src/poly.jl: bareiss_det, sylvester_matrix, subresultant (moved here in consolidation
#    step 2, 2026, which made them work on the polynomial types of alcyon and added
#    `subresultants` and the univariate methods).

# ---------------------------------------------------------------------------
# Determinants (Bareiss, fraction free), from the SLV port (src/poly.jl)

"""    bareiss_det(M) -- determinant of a square matrix of polynomials (fraction free)"""
function bareiss_det(M::AbstractMatrix{<:AbstractAlcyonPolynomial})
    n = size(M, 1)
    n == 0 && return MultivariatePolynomial(1)
    A = Matrix{MultivariatePolynomial}(multivariate.(M))
    sgn = 1
    prev = one(A[1, 1])
    for k in 1:n-1
        if iszero(A[k, k])
            piv = findfirst(i -> !iszero(A[i, k]), k+1:n)
            piv === nothing && return zero(A[1, 1])
            piv += k
            A[k, :], A[piv, :] = A[piv, :], A[k, :]
            sgn = -sgn
        end
        for i in k+1:n, j in k+1:n
            A[i, j] = divide_exact(A[k, k] * A[i, j] - A[i, k] * A[k, j], prev)
        end
        prev = A[k, k]
    end
    return sgn == 1 ? A[n, n] : -A[n, n]
end

"""    sylvester_matrix(a, b, v) -- the Sylvester matrix of a and b with respect to v
(rows: deg(b) shifts of a, then deg(a) shifts of b; Maple's convention)"""
function sylvester_matrix(a::AbstractAlcyonPolynomial, b::AbstractAlcyonPolynomial, v::Symbol)
    a, b = multivariate(a), multivariate(b)
    m, n = degree(a, v), degree(b, v)
    ca, cb = coefficients(a, v), coefficients(b, v)
    N = m + n
    Z = zero(a + b)
    S = [Z for _ in 1:N, _ in 1:N]
    for i in 1:n, k in 0:m
        S[i, i+m-k] = ca[k+1]
    end
    for i in 1:m, k in 0:n
        S[n+i, i+n-k] = cb[k+1]
    end
    return S
end
"""    sylvester_matrix(a, b) -- for univariate polynomials: a matrix of numbers"""
function sylvester_matrix(a::UnivariatePolynomial, b::UnivariatePolynomial)
    S = sylvester_matrix(multivariate(a), multivariate(b), var(a))
    return map(constant_value, S)
end

"""    subresultant(P, F, k, v)
The k-th (determinantal) subresultant polynomial of P and F with respect to v,
for k < min(deg P, deg F). From the SLV port (src/poly.jl)."""
function subresultant(P::AbstractAlcyonPolynomial, F::AbstractAlcyonPolynomial, k::Int, v::Symbol)
    P, F = multivariate(P), multivariate(F)
    p, q = degree(P, v), degree(F, v)
    cp, cf = coefficients(P, v), coefficients(F, v)
    nrows = p + q - 2k
    ncols = p + q - k
    Z = zero(P + F)
    rows = Vector{Vector{MultivariatePolynomial}}()
    # x^{q-k-1}P ... P, x^{p-k-1}F ... F ; column c corresponds to x^{ncols-c}
    for sh in q-k-1:-1:0
        row = MultivariatePolynomial[Z for _ in 1:ncols]
        for i in 0:p
            row[ncols-(i+sh)] = cp[i+1]
        end
        push!(rows, row)
    end
    for sh in p-k-1:-1:0
        row = MultivariatePolynomial[Z for _ in 1:ncols]
        for i in 0:q
            row[ncols-(i+sh)] = cf[i+1]
        end
        push!(rows, row)
    end
    M = [rows[r][c] for r in 1:nrows, c in 1:ncols]
    x = polyvar(v; base = AA.base_ring((P + F).p))
    S = Z
    for i in 0:k
        cols = vcat(collect(1:nrows-1), ncols - i)
        S = S + bareiss_det(M[:, cols]) * x^i
    end
    return S
end
subresultant(P::UnivariatePolynomial, F::UnivariatePolynomial, k::Int) =
    univariate(subresultant(P, F, k, var(P)), var(P))

"""
    subresultants(P, F, v) -> [S_0, S_1, ..., S_(m-1)],  m = min(deg P, deg F)

All determinantal subresultants of `P` and `F` with respect to `v`; `S_0` is the resultant
and the first `S_k` with a nonzero principal coefficient (coefficient of `v^k`) is the gcd up
to a constant factor.
"""
function subresultants(P::AbstractAlcyonPolynomial, F::AbstractAlcyonPolynomial, v::Symbol)
    m = min(degree(P, v), degree(F, v))
    return [subresultant(P, F, k, v) for k in 0:m-1]
end
subresultants(P::UnivariatePolynomial, F::UnivariatePolynomial) =
    [univariate(S, var(P)) for S in subresultants(P, F, var(P))]

# ---------------------------------------------------------------------------
# The PRS module of the SLV port (src/subres.jl): sign variations and the
# Sylvester-Habicht (Sturm-Habicht) sequence; sign permanences (`per`, from the Milne port).

"""
    PRS

Sign variations (`PRS.Var`) and permanences (`PRS.per`, from the Milne port) of a sequence,
and the Sylvester-Habicht sequence (`PRS.StHa`), port of the Maple module `PRS` (subres.mpl)
of SLV.
"""
module PRS

using ..Polynomials: MultivariatePolynomial, AbstractAlcyonPolynomial, multivariate, degree, lcoeff,
    prem, rem_exact, divide_exact, isconstant, constant_value, leading_coefficient, sign_variations

_lc_sgn(f::Number) = Int(sign(f))
function _lc_sgn(f::AbstractAlcyonPolynomial)
    iszero(f) && return 0
    # Maple's lcoeff(f) for a multivariate f is the coefficient of the lexicographically
    # leading monomial; we use the same convention (lex order of the ring of f).
    return Int(sign(leading_coefficient(multivariate(f))))
end

"""
    Var(L)

Number of sign variations in the list `L` (numbers or polynomials; for
polynomials the sign of the leading coefficient is used).  Zeros are skipped.
The count is `sign_variations` of the signs (reorganization by concept: one sign-variation
loop, in univariate.jl; the port's own loop was the same).
"""
Var(L) = sign_variations(map(_lc_sgn, L))

# from packages/Algebra/Polynomials/RootIsolation/milne.jl (per; the Milne port, Maple original
# by Zafeirakis Zafeirakopoulos), moved here beside Var in the reorganization by concept
"""
    per(L) -> Int

Number of sign permanences in the list of numbers `L` (pairs of consecutive
entries with the same sign, the second one non-zero), exactly as in the Maple code of
Milne: a zero followed by a non-zero entry counts as a permanence (`0 * x >= 0`), unlike
[`PRS.Var`](@ref), which skips zeros.
"""
function per(L)
    isempty(L) && return 0
    v = 0
    tmp = L[1]
    for i in 2:length(L)
        if L[i] != 0 && tmp * L[i] >= 0
            v += 1
        end
        tmp = L[i]
    end
    v
end

_sgnpow(e::Integer) = iseven(e) ? 1 : -1

"""
    StHa(a, b, x) -> Vector{MultivariatePolynomial}

Sylvester-Habicht sequence of `a` and `b` with respect to the variable `x`
(faithful port of PRS:-StHa; all divisions are exact).
"""
function StHa(a::AbstractAlcyonPolynomial, b::AbstractAlcyonPolynomial, x::Symbol)
    p = multivariate(a); q = multivariate(b)
    iszero(q) && return [p]
    n1 = degree(p, x); n2 = degree(q, x)
    lp = lcoeff(p, x); lq = lcoeff(q, x)
    suc = MultivariatePolynomial[p, q]
    local S0, S1, j, n
    if n1 > n2
        n = n1 - 1; d = n - n2
        if d != 0
            S1 = _sgnpow(div(d * (d + 1), 2)) * (lp * lq)^d * q
            S0 = _sgnpow(div((d + 2) * (d + 3), 2)) * lp^d * prem(p, q, x)[1]
            if !iszero(S0)
                push!(suc, S1, S0)
            else
                push!(suc, S1)
            end
        else
            S1 = q; S0 = -prem(p, q, x)[1]
            iszero(S0) || push!(suc, S0)
        end
        j = n2 - 1
    else
        n = n2; S1 = q; S0 = -rem_exact(lq^2 * p, q, x); j = n - 1
        iszero(S0) || push!(suc, S0)
    end
    R = lcoeff(S1, x)
    r = iszero(S0) ? -1 : degree(S0, x)
    while r >= 0
        if r > 0
            if r == j
                NS = divide_exact(prem(S1, S0, x)[1], (-R)^(j - r + 2))
                NS = NS * _sgnpow(div((j - r + 2) * (j - r + 3), 2))
                iszero(NS) || push!(suc, NS)
                S1 = S0; S0 = NS; R = lcoeff(S1, x); j = r - 1
            else
                for _ in r+1:j-1
                    push!(suc, zero(p))
                end
                Sr = divide_exact(prem(S1, S0, x)[1], R^(j - r + 2))
                S1 = divide_exact(lcoeff(S0, x)^(j - r) * S0, R^(j - r))
                S1 = S1 * _sgnpow(div((j - r) * (j - r + 1), 2))
                S0 = Sr * _sgnpow(div((j - r + 2) * (j - r + 3), 2))
                if !iszero(S0)
                    push!(suc, S1, S0)
                else
                    push!(suc, S1)
                end
                R = lcoeff(S1, x); j = r - 1
            end
        else
            if j > 0
                S1 = divide_exact(lcoeff(S0, x)^j * S0, R^j)
                S1 = S1 * _sgnpow(div(j * (j + 1), 2))
                push!(suc, S1)
            end
            S0 = zero(p)
        end
        r = iszero(S0) ? -1 : degree(S0, x)
    end
    suc
end

"""Print a polynomial remainder sequence (PRS:-display)."""
function display(io::IO, L)
    dd = length(L) - 1
    for (i, f) in enumerate(L)
        println(io, "S[", lpad(dd - i + 1, 2), "] : ", f)
    end
end
display(L) = display(stdout, L)

end # module PRS
