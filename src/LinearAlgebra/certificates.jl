# The certificates of alcyon.LinearAlgebra's computations: Lean proofs of their results
# (alcyon.Certification; the specifications in lean/Alcyon/Spec/LinearAlgebra.lean, the
# soundness theorems in lean/Alcyon/Checker/LinearAlgebra.lean).
#
#   _rank(M)   the rank over ℚ: RankSpec M r, from a factorization M = C * R through r
#              columns (rank ≤ r) and an invertible r × r minor with its inverse (rank ≥ r).
#
# Part of alcyon.LinearAlgebra (module file src/LinearAlgebra/LinearAlgebra.jl).
# Author: Zafeirakis Zafeirakopoulos, with Claude (2026).

# the reduced row echelon form of a rational matrix and its pivot columns (Gauss–Jordan
# elimination; it computes the witness, so it is independent of `_rank`, whose result is the
# claim)
function _rref(M::AbstractMatrix{Rational{BigInt}})
    M = copy(M)
    m, n = size(M)
    pivots = Int[]
    r = 0
    for c in 1:n
        r == m && break
        p = findfirst(i -> !iszero(M[i, c]), r+1:m)
        p === nothing && continue
        p += r
        r += 1
        M[r, :], M[p, :] = M[p, :], M[r, :]
        M[r, :] .//= M[r, c]
        for i in 1:m
            (i == r || iszero(M[i, c])) && continue
            M[i, :] .-= M[i, c] .* M[r, :]
        end
        push!(pivots, c)
    end
    return M, pivots
end

# the witness of the rank of M: (C, R, rows, cols, Inv) with C * R == M, C = M[:, cols] of
# size m × r, R the nonzero rows of the reduced row echelon form, and Inv the inverse of the
# minor M[rows, cols] (rows: the pivot columns of Cᵀ)
function _rank_witness(Q::AbstractMatrix{Rational{BigInt}})
    E, cols = _rref(Q)
    r = length(cols)
    C = Q[:, cols]
    R = E[1:r, :]
    _, rows = _rref(permutedims(C))
    minor = Q[rows, cols]
    Inv = _inverse(minor)
    return C, R, rows, cols, Inv
end

# the exact inverse of an invertible square rational matrix (Gauss–Jordan on [A | I])
function _inverse(A::AbstractMatrix{Rational{BigInt}})
    k = size(A, 1)
    E, piv = _rref(hcat(A, I_matrix(k)))
    piv == collect(1:k) || throw(ArgumentError("the matrix is singular"))
    return E[:, k+1:2k]
end

_lean_rat_matrix(m, n) = "Matrix (Fin $m) (Fin $n) ℚ"

"""
    Certification.certificate(::typeof(_rank), r, M)

The certificate that `r` is the rank over ℚ of `M` (`_rank(M)`), the witness of the rank of
certifying algorithms ([DBLP:journals/csr/McConnellMNS11](@cite)): the Lean theorem
`RankSpec M r` (lean/Alcyon/Spec/LinearAlgebra.lean), proved by `rank_of_certificate`
(lean/Alcyon/Checker/LinearAlgebra.lean) from a factorization `M = C * R` through `r` columns and
an invertible `r × r` minor with its inverse, both checked by the Lean kernel (`decide +kernel`).
Its `data` is the same witness for the compiled checker (`verify(cert; method = :compiled)`,
`checkRank` of lean/Alcyon/Compute/LinearAlgebra.lean, sound by `checkRank_sound`).
`M` is a `Rational{BigInt}` matrix, as for `_rank` (convert with `_exact_matrix`). A
`CertificateError` when `r` is not the rank.
"""
function Certification.certificate(::typeof(_rank), r::Integer, M::AbstractMatrix{Rational{BigInt}})
    cite("DBLP:journals/csr/McConnellMNS11")   # certifying algorithms: the rank witness
    Q = M
    m, n = size(Q)
    C, R, rows, cols, Inv = _rank_witness(Q)
    length(cols) == r ||
        throw(Certification.CertificateError("_rank returned $r, but the rank of the matrix is $(length(cols))"))
    # the witness is checked here too, so that a bad witness is an error of alcyon, not of Lean
    @assert C * R == Q && Q[rows, cols] * Inv == I_matrix(r)
    claim = "RankSpec ($(Certification.to_lean(Q)) : $(_lean_rat_matrix(m, n))) $r"
    proof = if r == 0
        "rank_zero_of_certificate _ (by decide +kernel)"
    else
        "rank_of_certificate _\n    ($(Certification.to_lean(C)) : $(_lean_rat_matrix(m, r)))\n" *
        "    ($(Certification.to_lean(R)) : $(_lean_rat_matrix(r, n)))\n" *
        "    $(Certification.to_lean_fin(rows)) $(Certification.to_lean_fin(cols))\n" *
        "    ($(Certification.to_lean(Inv)) : $(_lean_rat_matrix(r, r)))\n" *
        "    (by decide +kernel) (by decide +kernel)"
    end
    name = "rank_" * string(hash((Q, r)); base = 16)
    # the same certificate for the compiled checker (lean/Main.lean, checkRank)
    json_rows(A) = [[Certification.to_lean(A[i, j]) for j in 1:size(A, 2)] for i in 1:size(A, 1)]
    data = Dict{String,Any}("kind" => "rank", "m" => m, "n" => n, "r" => r, "M" => json_rows(Q),
                            "C" => json_rows(C), "R" => json_rows(R), "rows" => rows .- 1,
                            "cols" => cols .- 1, "Inv" => json_rows(Inv))
    return Certification.Certificate(name, claim, proof;
                                     opens = ["Alcyon.LinearAlgebra"],
                                     source = "alcyon.LinearAlgebra._rank of a $m × $n matrix: $r",
                                     data)
end

I_matrix(k) = Rational{BigInt}[i == j for i in 1:k, j in 1:k]
