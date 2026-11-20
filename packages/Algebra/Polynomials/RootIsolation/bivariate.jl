# Real solving of bivariate polynomial systems. Part of alcyon.Algebra.Polynomials.RootIsolation.
# Authors and origin: the SLV port (Julia port of the Maple library SLV; original author not
# recorded in its source files): src/SLV.jl (this file, moved with git mv; Maple SLV.mpl of
# https://github.com/zafeirakopoulos/milne and https://github.com/zafeirakopoulos/PTOPO, the
# newer PTOPO copy, 2021-2024, being the base): solve_2 and solve_h_2.
# Consolidation step 2 (2026): the rest of SLV.jl moved to alcyon.Arithmetic
# (real_algebraic_numbers.jl: compare, sign_at_1, sign_at_2, ...) and solve_1 to descartes.jl;
# the polynomials are those of alcyon.Algebra.Polynomials.

"""
    solve_2(F, XX = :x, YY = :y) -> Vector{Vector{RootOf}}

Real solutions `[alpha, beta]` of the bivariate system `F = [f1, f2]`, sorted
lexicographically.  The system must have finitely many complex solutions.
"""
function solve_2(F::AbstractVector, XX::Symbol = :x, YY::Symbol = :y)
    f1, f2 = MPoly(F[1]), MPoly(F[2])
    Rx = resultant(f1, f2, YY)
    Ry = resultant(f1, f2, XX)
    (iszero(Rx) || iszero(Ry)) && error("solve_2: the system is not zero-dimensional")
    xs = solve_1(Rx)
    ys = solve_1(Ry)
    Lab = Vector{RootOf}[]
    for a in xs, b in ys
        if sign_at_2(f1, a, b, XX, YY) == 0 && sign_at_2(f2, a, b, XX, YY) == 0
            push!(Lab, [copy_rootof(a), copy_rootof(b)])
        end
    end
    _msort(Lab, (p, q) -> (c = compare(p[1], q[1]); c < 0 || (c == 0 && compare(p[2], q[2]) < 0)))
end

"""
    solve_h_2(h, SS = :s, TT = :t) -> (pairs, Tsol)

Real solving of the symmetric system of "associated polynomials" `h = [h1, h2]`
in `(s, t)` (needed by PTOPO).  Returns `Tsol`, the real roots of
`resultant(h1, h2, SS)`, and the list of index pairs `[i, j]` such that
`(t, s) = (Tsol[i], Tsol[j])` is a real solution.
"""
function solve_h_2(h::AbstractVector, SS::Symbol = :s, TT::Symbol = :t)
    TSsols = solve_2(h, TT, SS)
    Rt = resultant(MPoly(h[1]), MPoly(h[2]), SS)
    Tsol = solve_1(Rt)
    p = Vector{Int}[]
    for (i, tt) in enumerate(Tsol)
        for j in eachindex(TSsols)
            compare(TSsols[j][1], tt) == 0 || continue
            Ssol = TSsols[j][2]; set_var!(Ssol, TT)
            jy = findfirst(r -> compare(r, Ssol) == 0, Tsol)
            jy === nothing && continue
            push!(p, [i, jy])
        end
    end
    return p, Tsol
end
