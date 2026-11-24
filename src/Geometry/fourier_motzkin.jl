# Fourier–Motzkin elimination: the projection of a system of linear inequalities (strict and
# non-strict) and its feasibility, exactly over the rationals. Part of alcyon.Geometry
# (included by src/Geometry/Geometry.jl).
# Author: Zafeirakis Zafeirakopoulos (2026), for the consistency of the guards of the parametric
# elimination of Polyhedral Omega (cones.jl, `parametric_eliminate_coordinates`).

export fourier_motzkin, fourier_motzkin_feasible

# a row a·x ≥ c (a·x > c when strict)

_fm_rows(A::AbstractMatrix, b::AbstractVector, strict::AbstractVector{Bool}) =
    Tuple{Vector{Rational{BigInt}},Rational{BigInt},Bool}[(Rational{BigInt}.(A[i, :]), Rational{BigInt}(b[i]), Bool(strict[i]))
                                                         for i in axes(A, 1)]

# a row without variables that no point satisfies (0 ≥ c with c > 0, 0 > c with c ≥ 0)
_fm_violated((a, c, strict)::Tuple{Vector{Rational{BigInt}},Rational{BigInt},Bool}) = all(iszero, a) && (strict ? c >= 0 : c > 0)
# a row without variables that every point satisfies
_fm_trivial((a, c, strict)::Tuple{Vector{Rational{BigInt}},Rational{BigInt},Bool}) = all(iszero, a) && (strict ? c < 0 : c <= 0)

# eliminate the variable `j` from `rows`; `nothing` when the result would exceed `maxrows`
function _fm_eliminate(rows::Vector{Tuple{Vector{Rational{BigInt}},Rational{BigInt},Bool}}, j::Int, maxrows)
    pos = Tuple{Vector{Rational{BigInt}},Rational{BigInt},Bool}[]
    neg = Tuple{Vector{Rational{BigInt}},Rational{BigInt},Bool}[]
    rest = Tuple{Vector{Rational{BigInt}},Rational{BigInt},Bool}[]
    for r in rows
        r[1][j] > 0 ? push!(pos, r) : r[1][j] < 0 ? push!(neg, r) : push!(rest, r)
    end
    maxrows !== nothing && length(rest) + length(pos) * length(neg) > maxrows && return nothing
    for (ap, cp, sp) in pos, (an, cn, sn) in neg
        # the positive combination (-an[j]) * row_p + ap[j] * row_n, in which x_j cancels
        λp, λn = -an[j], ap[j]
        a = λp .* ap .+ λn .* an
        c = λp * cp + λn * cn
        # scaled (the largest absolute coefficient 1), so that equal rows are found
        m = maximum(abs, a)
        iszero(m) || (a ./= m; c /= m)
        push!(rest, (a, c, sp || sn))
    end
    return unique(filter(!_fm_trivial, rest))
end

"""
    fourier_motzkin(A, b; strict = falses(length(b)), eliminate = 1:size(A, 2), maxrows = nothing)
        -> (A′, b′, strict′)

Fourier–Motzkin elimination: the projection of the system `A x ≥ b` (row `i` strict,
`A[i,:] x > b[i]`, when `strict[i]`) that eliminates the variables `eliminate`. The result
is a system `A′ y ≥ b′` (strict rows `strict′`) in the remaining variables `y` (the columns not
in `eliminate`, in their order): a point `y` satisfies it if and only if some values of the
eliminated variables extend it to a solution of the system. Exact, over the rationals
(`Rational{BigInt}`); rows without variables that always hold are dropped, duplicates removed.
The number of rows can grow quadratically at each step: with `maxrows`, `nothing` is returned
as soon as a step would produce more rows. (2026, Zafeirakis Zafeirakopoulos)

# Examples
```julia
using alcyon.Geometry: fourier_motzkin
# x ≥ y, y ≥ 1, x < 3 (that is, -x > -3): eliminate y
A, b, s = fourier_motzkin([1 -1; 0 1; -1 0], [0, 1, -3]; strict = [false, false, true], eliminate = [2])
# x ≥ 1 and -x > -3: 1 ≤ x < 3
```
"""
function fourier_motzkin(A::AbstractMatrix, b::AbstractVector; strict::AbstractVector{Bool} = falses(length(b)),
                         eliminate = 1:size(A, 2), maxrows::Union{Nothing,Integer} = nothing)
    size(A, 1) == length(b) == length(strict) ||
        throw(DimensionMismatch("fourier_motzkin: A has $(size(A, 1)) rows, b has $(length(b)) and strict $(length(strict)) entries"))
    rows = unique(filter(!_fm_trivial, _fm_rows(A, b, strict)))
    for j in eliminate
        rows = _fm_eliminate(rows, j, maxrows)
        rows === nothing && return nothing
    end
    keep = [j for j in 1:size(A, 2) if !(j in eliminate)]
    A′ = isempty(rows) ? zeros(Rational{BigInt}, 0, length(keep)) :
         permutedims(reduce(hcat, [r[1][keep] for r in rows]))
    return A′, Rational{BigInt}[r[2] for r in rows], Bool[r[3] for r in rows]
end

"""
    fourier_motzkin_feasible(A, b; strict = falses(length(b)), maxrows = nothing) -> Bool or nothing

Whether the system `A x ≥ b` (row `i` strict, `A[i,:] x > b[i]`, when `strict[i]`) has a
rational solution, by [`fourier_motzkin`](@ref) elimination of all the variables (exact; it
stops as soon as a row without variables is violated). `nothing` when a step would produce more
than `maxrows` rows (undecided). An infeasible system has no integer solution either. (2026,
Zafeirakis Zafeirakopoulos)

# Examples
```julia
using alcyon.Geometry: fourier_motzkin_feasible
fourier_motzkin_feasible([1 0; 0 1; -1 -1], [0, 0, 0]; strict = [false, false, true])   # false: x, y ≥ 0, x + y < 0
```
"""
function fourier_motzkin_feasible(A::AbstractMatrix, b::AbstractVector; strict::AbstractVector{Bool} = falses(length(b)),
                                  maxrows::Union{Nothing,Integer} = nothing)
    size(A, 1) == length(b) == length(strict) ||
        throw(DimensionMismatch("fourier_motzkin_feasible: A has $(size(A, 1)) rows, b has $(length(b)) and strict $(length(strict)) entries"))
    rows = _fm_rows(A, b, strict)
    any(_fm_violated, rows) && return false
    rows = unique(filter(!_fm_trivial, rows))
    for j in 1:size(A, 2)
        rows = _fm_eliminate(rows, j, maxrows)
        rows === nothing && return nothing
        any(_fm_violated, rows) && return false
    end
    return true
end
