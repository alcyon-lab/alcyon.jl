# Julia port of SLV (Maple library for real algebraic numbers); original author not recorded in the source files.
# Source: subres.mpl (module PRS) from https://github.com/zafeirakopoulos/milne and https://github.com/zafeirakopoulos/PTOPO. Ported 2026-11-20.
#
# subres.jl -- the PRS submodule: sign variations and the Sylvester-Habicht
# (Sturm-Habicht) sequence.

module PRS

import ..SLV
using ..SLV: MPoly, QQ, degree, lcoeff, prem, rem_exact, divide_exact, polyvar

_lc_sgn(f::Number) = Int(sign(f))
function _lc_sgn(f::MPoly)
    iszero(f) && return 0
    # Maple's lcoeff(f) for a multivariate f is the coefficient of the
    # lexicographically leading monomial; we use the same convention.
    vs = SLV.vars(f)
    isempty(vs) && return Int(sign(SLV.constant_value(f)))
    Int(sign(f.terms[SLV._leadterm(f)]))
end

"""
    Var(L)

Number of sign variations in the list `L` (numbers or polynomials; for
polynomials the sign of the leading coefficient is used).  Zeros are skipped.
"""
function Var(L)
    isempty(L) && return 0
    s = _lc_sgn(L[1])
    SIGN = s > 0 ? 1 : (s == 0 ? 0 : -1)
    variations = 0
    for i in 2:length(L)
        t = _lc_sgn(L[i])
        if SIGN == 0 && t > 0
            SIGN = 1
        elseif SIGN == 0 && t < 0
            SIGN = -1
        end
        if t > 0 && SIGN < 0
            variations += 1; SIGN = 1
        elseif t < 0 && SIGN > 0
            variations += 1; SIGN = -1
        end
    end
    variations
end

_sgnpow(e::Integer) = iseven(e) ? 1 : -1

"""
    StHa(a, b, x) -> Vector{MPoly}

Sylvester-Habicht sequence of `a` and `b` with respect to the variable `x`
(faithful port of PRS:-StHa; all divisions are exact).
"""
function StHa(a::MPoly, b::MPoly, x::Symbol)
    p = a; q = b
    iszero(q) && return [p]
    n1 = degree(p, x); n2 = degree(q, x)
    lp = lcoeff(p, x); lq = lcoeff(q, x)
    suc = MPoly[p, q]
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
                    push!(suc, MPoly())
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
            S0 = MPoly()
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
