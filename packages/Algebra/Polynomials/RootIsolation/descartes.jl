# Real root isolation by Descartes' rule of signs with bisection; univariate real solving.
# Part of alcyon.Algebra.Polynomials.RootIsolation.
# Authors and origin: the SLV port (Julia port of the Maple library SLV; original author not
# recorded in its source files; ported 2026 for alcyon):
#  - src/upoly.jl (this file, moved with git mv): descartes_count, root_bound,
#    isolate_real_roots (they replace Maple's `RootFinding[Isolate]` used by SLV:-solve_1; they
#    are not part of the original Maple code). Its dense helpers (ueval, ugcd, usqfree, ushift,
#    uscale, signvar, ...) became operations of UnivariatePolynomial (univariate.jl) and
#    simplest_rational_between moved to alcyon.Arithmetic (continued_fractions.jl).
#  - src/SLV.jl: solve_1 (SLV:-solve_1), moved here.
# Consolidation step 2 (2026): works on UnivariatePolynomial; `descartes` gives the isolating
# intervals in the common format of this module.

using ....Citation: cite     # the papers implemented here, cited inside the functions

"""Descartes bound on the number of roots of p in the open interval (a, b)."""
function descartes_count(p::UnivariatePolynomial, a, b)
    q = scale(taylor_shift(p, a), b - a)  # roots in (0,1)
    sign_variations(taylor_shift(reversal(q), one(QQRat)))
end
# (reorganization by concept: the port's reversal_full(q), "x^n q(1/x) keeping the degree", was
# the same polynomial as Polynomials.reversal, rebuilt over QQ; it is replaced by reversal)

"""Power of two strictly bigger than the absolute value of every root (Cauchy)."""
function root_bound(p::UnivariatePolynomial)
    cs = coefficients(p)
    lc = abs(cs[end])
    m = maximum(abs(c) for c in cs[1:end-1]; init = zero(QQRat))
    B = 1 + m / lc
    k = 0
    while big(2)^k <= B
        k += 1
    end
    QQRat(big(2)^k)
end

"""
    isolate_real_roots(p) -> (rational_roots, intervals, p_deflated)

Exact isolation of the real roots of a square-free polynomial `p`.  Rational roots
are returned exactly; every other root gets an open isolating interval `(a, b)`
with rational endpoints that are not roots and that contains no rational root;
the intervals isolate the roots of `p_deflated` = p / prod (x - r) over the rational roots r.
"""
function isolate_real_roots(p::UnivariatePolynomial)
    cite("DBLP:conf/issac/CollinsA76")   # real root isolation by Descartes' rule of signs
    rats = QQRat[]
    ints = Tuple{QQRat,QQRat}[]
    degree(p) <= 0 && return rats, ints, p
    x = UnivariatePolynomial([0, 1], var(p))
    B = root_bound(p)
    stack = [(-B, B)]
    while !isempty(stack)
        a, b = pop!(stack)
        v = descartes_count(p, a, b)
        if v == 0
            continue
        elseif v == 1
            push!(ints, (a, b))
        else
            m = (a + b) / 2
            if iszero(evaluate(p, m))
                # deflate the rational root and start again
                q = divide_exact(p, x - m)
                r2, i2, q2 = isolate_real_roots(q)
                return sort!(vcat(rats, [m], r2)), i2, q2
            end
            push!(stack, (m, b))
            push!(stack, (a, m))
        end
    end
    # detect rational roots that sit strictly inside isolating intervals
    pz = primitive_part(p)
    L = abs(numerator(leading_coefficient(pz)))
    keep = Tuple{QQRat,QQRat}[]
    for (a, b) in ints
        sa = Int(sign(evaluate(p, a)))
        while (b - a) * L * L >= 1
            m = (a + b) / 2
            sm = Int(sign(evaluate(p, m)))
            if sm == 0
                push!(rats, m); a = b = m; break
            elseif sm == sa
                a = m
            else
                b = m
            end
        end
        a == b && continue
        r = simplest_rational_between(a, b)
        if a < r < b && denominator(r) <= L && iszero(evaluate(p, r))
            push!(rats, r)
        else
            push!(keep, (a, b))
        end
    end
    pd = p
    for r in rats
        pd = divide_exact(pd, x - r)
    end
    sort!(rats), keep, pd
end

"""
    descartes(p) -> Vector{Tuple{Rational{BigInt},Rational{BigInt}}}

The real roots of the univariate polynomial `p` (any, not necessarily square-free), isolated
by Descartes' rule of signs and bisection (Collins and Akritas,
[DBLP:conf/issac/CollinsA76](@cite)): sorted, pairwise disjoint intervals, `(r, r)` for
a rational root `r` and the open interval `(a, b)` for each other root.
"""
function descartes(p::AbstractAlcyonPolynomial)
    cite("DBLP:conf/issac/CollinsA76")
    u = UPoly(univariate(p))
    degree(u) <= 0 && return Tuple{QQRat,QQRat}[]
    rats, ints, _ = isolate_real_roots(squarefree_part(u))
    return sort!(vcat([(r, r) for r in rats], ints))
end

"""
    solve_1(F) -> Vector{RootOf}

Real roots of the univariate polynomial `F` (with multiplicities stored in the
`mult` field), sorted increasingly.  (SLV:-solve_1; the isolation is `isolate_real_roots`.)
"""
function solve_1(F)
    F = MPoly(F)
    vs = vars(F)
    length(vs) > 1 && error("Not univariate polynomial")
    isempty(vs) && return RootOf[]
    XX = vs[1]
    f = normalize(UPoly(univariate(F, XX)))   # positive leading coefficient, integer coefficients
    sol = RootOf[]
    for (g, m) in squarefree_factorization(f)
        rats, ints, gd = isolate_real_roots(g)
        for r in rats
            push!(sol, rootof(UPoly([-r, 1], XX), XX, (r, r), m))
        end
        for I in ints
            push!(sol, rootof(gd, XX, I, m))
        end
    end
    return _msort(sol, compare_by_refinement_only)
end
