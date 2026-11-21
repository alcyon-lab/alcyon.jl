# Exact linear algebra over the rationals: conversion of entries and matrices to
# Rational{BigInt} (`_exact`, `_exact_matrix`) and the rank by Gaussian elimination over QQ
# (`_rank`). Internal helpers (not exported); alcyon.Geometry imports them (cones, polyhedra,
# polytopes, fans, Minkowski decomposition).
#
# Part of alcyon.LinearAlgebra (module file packages/LinearAlgebra/LinearAlgebra.jl). Written in
# consolidation step 1 (2026; Zafeirakis Zafeirakopoulos, with Claude) in
# packages/Geometry/cones.jl; moved here in the concept-placement pass (2026): rank over QQ is
# linear algebra, not a property of cones, and alcyon.LinearAlgebra is loaded before
# alcyon.Geometry. (alcyon.Algebra's `_exact_entry`, rational_functions.jl, does the same
# conversion of one entry, but Algebra is loaded before this module, so it keeps its own.)

# from packages/Geometry/cones.jl (_exact, _exact_matrix; concept-placement pass), original
# author Zafeirakis Zafeirakopoulos (consolidation step 1)
# the exact value of a number (or of a numeric `Symbolic.Value`) as a `Rational{BigInt}`
_exact(x::Value) = _exact(convert(Number, x))
_exact(x::Number) = Rational{BigInt}(x)

# the matrix `M` with its entries converted to `Rational{BigInt}` (see `_exact`)
_exact_matrix(M::AbstractMatrix) = Rational{BigInt}[_exact(x) for x in M]

# from packages/Geometry/cones.jl (_rank; concept-placement pass), original author Zafeirakis
# Zafeirakopoulos (consolidation step 1)
# the rank of a rational matrix, by Gaussian elimination over the rationals
function _rank(M::AbstractMatrix{Rational{BigInt}})
    M = copy(M)
    m, n = size(M)
    r = 0
    for c in 1:n
        p = findfirst(i -> !iszero(M[i, c]), r+1:m)
        p === nothing && continue
        p += r
        r += 1
        M[r, :], M[p, :] = M[p, :], M[r, :]
        for i in r+1:m
            iszero(M[i, c]) && continue
            M[i, :] -= (M[i, c] / M[r, c]) * M[r, :]
        end
        r == m && break
    end
    return r
end
