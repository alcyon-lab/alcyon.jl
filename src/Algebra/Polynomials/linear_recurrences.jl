# Linearly recurrent sequences: the shortest linear recurrence of a sequence over a field and
# its connection / minimal polynomial (Berlekamp–Massey). Part of alcyon.Algebra.Polynomials.
# Written in consolidation step 4 (2026) as part of the alcyon API of sparse_interpolation.jl
# (GFPolyhedraArithmetic's sparse interpolation, Betsani and Zafeirakis Zafeirakopoulos, uses
# its own black-box variants number_of_monomials_bm_*); moved here in the reorganization by
# concept: the functions take only a sequence (no black box, no interpolation points).

using ...Citation: cite      # the papers implemented here, cited inside the functions

# from packages/Algebra/Polynomials/sparse_interpolation.jl (berlekamp_massey,
# minimal_polynomial; consolidation step 4)
"""
    berlekamp_massey(s) -> (L, Λ)

The Berlekamp–Massey algorithm over a field (exact: integers are converted to
`Rational{BigInt}`): the shortest linear recurrence `s[k] + Λ[2] s[k-1] + … + Λ[L+1] s[k-L] = 0`
(`k > L`) generating the sequence `s`; `Λ = [1, Λ[2], …, Λ[L+1]]` are the coefficients of the
connection polynomial `1 + Λ_1 z + … + Λ_L z^L`. If `s_k = Σ_{j=1}^t c_j m_j^k` with distinct
`m_j` and `length(s) ≥ 2t`, then `L = t` and the `m_j` are the roots of
`z^L + Λ_1 z^{L-1} + … + Λ_L` (`reverse(Λ)`, see [`minimal_polynomial`](@ref)).

The textbook algorithm ([DBLP:journals/tit/Massey69](@cite)); GFPolyhedraArithmetic's
black-box variants (with early termination) are `number_of_monomials_bm_list` …
`number_of_monomials_bm_pol4`.
"""
function berlekamp_massey(s::AbstractVector)
    cite("DBLP:journals/tit/Massey69")   # the Berlekamp–Massey algorithm
    x = [s[i] isa Union{Integer,Rational} ? Rational{BigInt}(s[i]) : s[i] for i in eachindex(s)]
    isempty(x) && return 0, [1]
    o = one(x[1])
    C = [o]; B = [o]
    L = 0; m = 1; b = o
    for n in 1:length(x)
        d = x[n]
        for i in 1:L
            d += C[i+1] * x[n-i]
        end
        if iszero(d)
            m += 1
        elseif 2L <= n - 1
            T = copy(C)
            coef = d / b
            C = vcat(C, fill(zero(o), max(0, length(B) + m - length(C))))
            for i in eachindex(B)
                C[i+m] -= coef * B[i]
            end
            L = n - L; B = T; b = d; m = 1
        else
            coef = d / b
            C = vcat(C, fill(zero(o), max(0, length(B) + m - length(C))))
            for i in eachindex(B)
                C[i+m] -= coef * B[i]
            end
            m += 1
        end
    end
    return L, C[1:L+1]
end

"""
    minimal_polynomial(s) -> Vector

The coefficients `[1, Λ_1, …, Λ_L]` of the minimal polynomial `z^L + Λ_1 z^{L-1} + … + Λ_L`
of the linearly recurrent sequence `s` (highest degree first), by [`berlekamp_massey`](@ref).
"""
function minimal_polynomial(s::AbstractVector)
    cite("DBLP:journals/tit/Massey69")   # the Berlekamp–Massey algorithm
    return berlekamp_massey(s)[2]
end
