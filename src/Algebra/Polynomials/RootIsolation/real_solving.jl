# Real solving into real algebraic numbers (RootOf): the real roots of univariate polynomials
# and the real solutions of bivariate systems by resultant projection (SLV port).
# Part of alcyon.Algebra.Polynomials.RootIsolation.
# Authors and origin: the SLV port (Julia port of the Maple library SLV; original author not
# recorded in its source files): src/SLV.jl (this file, moved with git mv; Maple SLV.mpl of
# https://github.com/zafeirakopoulos/milne and https://github.com/zafeirakopoulos/PTOPO, the
# newer PTOPO copy, 2021-2024, being the base): solve_1, solve_2 and solve_h_2.
# Consolidation step 2 (2026): the rest of SLV.jl moved to alcyon.Arithmetic
# (real_algebraic_numbers.jl: compare, sign_at_1, sign_at_2, ...) and solve_1 to descartes.jl;
# the polynomials are those of alcyon.Algebra.Polynomials.
# Reorganization by concept: the file was bivariate.jl (renamed with git mv); solve_1, the
# univariate real-solving front end (square-free factorization, isolation, RootOf), moved back
# here from descartes.jl, ahead of solve_2 and solve_h_2, which call it.

using ....Citation: cite     # the papers implemented here, cited inside the functions

# from src/Algebra/Polynomials/RootIsolation/descartes.jl (solve_1; the SLV port)
"""
    solve_1(F) -> Vector{RootOf}

Real roots of the univariate polynomial `F` (with multiplicities stored in the
`mult` field), sorted increasingly.  (SLV:-solve_1; the isolation is `isolate_real_roots`.)
"""
function solve_1(F)
    cite("DBLP:conf/issac/CollinsA76")   # real root isolation by Descartes' rule of signs
    F = MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(F)
    vs = vars(F)
    length(vs) > 1 && error("Not univariate polynomial")
    isempty(vs) && return RootOf[]
    XX = vs[1]
    # positive leading coefficient, integer coefficients
    f = normalize(UnivariatePolynomial{Nemo.QQPolyRingElem,Algebra.QQ}(univariate(F, XX)))
    sol = RootOf[]
    for (g, m) in squarefree_factorization(f)
        rats, ints, gd = isolate_real_roots(g)
        for r in rats
            push!(sol, rootof(UnivariatePolynomial{Nemo.QQPolyRingElem,Algebra.QQ}([-r, 1], XX), XX, (r, r), m))
        end
        for I in ints
            push!(sol, rootof(gd, XX, I, m))
        end
    end
    return _msort(sol, compare_by_refinement_only)
end


"""
    solve_2(F, XX = :x, YY = :y) -> Vector{Vector{RootOf}}

Real solutions `[alpha, beta]` of the bivariate system `F = [f1, f2]`, sorted
lexicographically.  The system must have finitely many complex solutions.
"""
function solve_2(F::AbstractVector, XX::Symbol = :x, YY::Symbol = :y)
    cite("DBLP:journals/jsc/DiochnosET09")   # bivariate real solving by resultant projection
    f1, f2 = MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(F[1]), MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(F[2])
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
    cite("DBLP:journals/jsc/KatsamakiRTZ23")   # PTOPO: the associated polynomials
    TSsols = solve_2(h, TT, SS)
    Rt = resultant(MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(h[1]),
                   MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(h[2]), SS)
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

# ---------------------------------------------------------------------------------------
# the continued fraction of the largest positive root of a polynomial
# from src/Arithmetic/continued_fractions.jl (ContinuedFraction(p::UnivariatePolynomial)
# and ContinuedFraction(p::Polynomials.AbstractPolynomial); h sabri, RootIsolation,
# AlgebraicNumber.jl), moved here in the reorganization by concept: h sabri's expansion of the
# polynomial (integer bisection between root bounds, then x -> 1/(x - a0)) repeated the
# expansion of a RootOf (ContinuedFraction(::RootOf), alcyon.Arithmetic), so the root is
# isolated here by solve_1 (RootIsolation is loaded after alcyon.Arithmetic) and expanded there.
# Documented in the ContinuedFraction docstring (alcyon.Arithmetic).
import ....Arithmetic: ContinuedFraction
function ContinuedFraction(p::UnivariatePolynomial)
    pos = filter(r -> r > 0, solve_1(MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(p)))
    isempty(pos) && throw(ArgumentError("ContinuedFraction: the polynomial $p has no positive real root"))
    return ContinuedFraction(last(pos))
end
ContinuedFraction(p::PolynomialsJL.AbstractPolynomial) = ContinuedFraction(UnivariatePolynomial(p))
