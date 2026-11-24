# Real root isolation of bivariate polynomial systems with Milne's volume function.
# Part of alcyon.Algebra.Polynomials.RootIsolation.
# Authors and origin: Julia port (2026) of Milne (Maple) by Zafeirakis Zafeirakopoulos,
# https://github.com/zafeirakopoulos/milne: src/Milne.jl of the port (this file, moved with git
# mv; it was the module alcyon.Algebra.Polynomials.Milne, now an alias, see compat.jl).
# Consolidation step 2 (2026): a file of RootIsolation (no module), on the polynomial types of
# alcyon.Algebra.Polynomials (its PRS module gives the Sylvester-Habicht sequence). The boxes
# are `[a, b, c, d]` vectors as in the Maple code; `alcyon.Arithmetic.Box2D(box)` converts one.
#
# Isolation of the real solutions of a bivariate system `h1 = h2 = 0` with Milne's
# volume function and a subdivision based on sign permanences (PRS.per) of a Sylvester-Habicht
# sequence.

# per(L), the number of sign permanences of a list, is PRS.per (subresultants.jl; moved there,
# beside PRS.Var, in the reorganization by concept); RootIsolation imports and exports it.

"""
    MaxBoundRoots(p; bound = :maple) -> Rational

`bound = :maple` (default) is the Maple procedure: `max(1, |c_1 / c_r|)` over the
coefficients `c_r` of `p`, where `c_1` is the first element of Maple's
`[coeffs(p)]`.  Maple lists the leading coefficient first for these polynomials
(this is the choice that reproduces the README example), so `c_1 = lcoeff(p)`.
Note that this is *not* a bound on the roots in general (e.g. `x^2 - 100`).
`bound = :cauchy` uses the Cauchy bound `1 + max |c_r / lcoeff(p)|` instead.
"""
function MaxBoundRoots(p::AbstractAlcyonPolynomial; bound::Symbol = :maple)
    v = vars(p)
    isempty(v) && return Rational{BigInt}(1)
    cs = [constant_value(c) for c in coefficients(p, v[1]) if !iszero(c)]
    lc = cs[end]
    # the Cauchy bound is Polynomials.cauchy_bound (root_bounds.jl, reorganization by concept)
    bound == :cauchy && return cauchy_bound(univariate(p, v[1]))
    bound == :maple || error("bound must be :maple or :cauchy")
    tmp = Rational{BigInt}(1)
    for r in cs
        tmp = max(tmp, abs(lc / r))
    end
    tmp
end

using ....Citation: cite     # the papers implemented here, cited inside the functions

"""
    computeVF(h1, h2; x = :x, y = :y, u = :u, t = :t, s = :s) -> (S0, S1)

Milne's volume function `S0(u, t, s) = Res_x(Res_y(h1, U), Res_y(h2, U))` with
`U = u + (x - t)(y - s)`, divided by the largest power of `u`, and its derivative
`S1 = dS0/du` (on Milne's volume function see [DBLP:journals/jsc/BriandR09](@cite)).
"""
function computeVF(h1, h2; x::Symbol = :x, y::Symbol = :y, u::Symbol = :u, t::Symbol = :t, s::Symbol = :s)
    cite("DBLP:journals/jsc/BriandR09")   # Milne's volume function
    X, Y, U, T, S = polyvar(x), polyvar(y), polyvar(u), polyvar(t), polyvar(s)
    upol = U + (X - T) * (Y - S)
    S0 = resultant(resultant(MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(h1), upol, y),
                   resultant(MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(h2), upol, y), x)
    S0 = divide_exact(S0, U^ldegree(S0, u))
    S1 = derivative(S0, u)
    return S0, S1
end

"""Not ported: the Maple version uses `mbezout` (multivariate Bezout matrix)."""
computeVF_multires(h1, h2; kwargs...) =
    error("computeVF_multires is not ported (it relies on Maple's mbezout); use computeVF")

"""
    computeInitialBox(h1, h2; x = :x, y = :y, bound = :maple) -> [xmin, xmax, ymin, ymax]

Initial box `[-ceil(b1), ceil(b1)+1] x [-ceil(b2), ceil(b2)+1]` where `b1`, `b2`
are [`MaxBoundRoots`](@ref) of the resultants eliminating `y` and `x`.
"""
function computeInitialBox(h1, h2; x::Symbol = :x, y::Symbol = :y, bound::Symbol = :maple)
    b1 = MaxBoundRoots(resultant(MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(h1),
                                 MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(h2), y); bound)
    b2 = MaxBoundRoots(resultant(MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(h1),
                                 MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(h2), x); bound)
    # (the Maple code writes ceil(abs(b1)+1) for the x-range and ceil(abs(b2))+1
    # for the y-range; both are the same for rational b)
    return Rational{BigInt}[-ceil(abs(b1)), ceil(abs(b1) + 1), -ceil(abs(b2)), ceil(abs(b2)) + 1]
end

"""
    computePRS(S0, S1, selector; u = :u) -> Vector{MultivariatePolynomial{Nemo.QQMPolyRingElem,QQ}}

Sylvester-Habicht sequence of `S0, S1` in `u`, evaluated at `u = 0`
(selector 1).  Selectors 2 (subresultant PRS) and 3 (primitive PRS) call
procedures that do not exist in the Maple PRS module and are not ported.
"""
function computePRS(S0::AbstractAlcyonPolynomial, S1::AbstractAlcyonPolynomial, selector::Integer = 1; u::Symbol = :u)
    cite("DBLP:journals/jsc/BriandR09")   # Milne's volume function
    if selector == 1
        return [subs(f, u => 0) for f in PRS.StHa(S0, S1, u)]
    end
    error("computePRS: selector $selector is not available (only 1 = Sylvester-Habicht is ported)")
end

"""
    subdiv2(M, bbox; t = :t, s = :s, max_loops = 10^6) -> Vector{Vector{Rational{BigInt}}}

Subdivision of `bbox = [a, b, c, d]`: a box is a solution box when
`E = -(per(M1) + per(M2) - per(M3) - per(M4)) / 2 == 1`, where `Mi` is the
sequence `M` evaluated at the corners of the box; boxes with `E == 0` are
discarded, other boxes are split into four.
"""
function subdiv2(M::AbstractVector{<:AbstractAlcyonPolynomial}, bbox; t::Symbol = :t, s::Symbol = :s, max_loops::Integer = 10^6)
    cite("DBLP:journals/jsc/BriandR09")   # Milne's volume function
    sols = Vector{Rational{BigInt}}[]
    lob = [Rational{BigInt}.(collect(bbox))]
    loops = 0
    ev(a, b) = [constant_value(subs(f, t => a, s => b)) for f in M]
    while !isempty(lob)
        loops += 1
        loops > max_loops && error("subdiv2: more than $max_loops boxes examined")
        box = popfirst!(lob)
        M1 = ev(box[2], box[3])
        M2 = ev(box[1], box[4])
        M3 = ev(box[2], box[4])
        M4 = ev(box[1], box[3])
        if iszero(M1[end]) || iszero(M2[end]) || iszero(M3[end]) || iszero(M4[end])
            @warn "FAIL! Last element was 0..."
            return Vector{Rational{BigInt}}[]
        end
        E = -(PRS.per(M1) + PRS.per(M2) - PRS.per(M3) - PRS.per(M4)) // 2
        if E != 0
            if E == 1
                push!(sols, copy(box))
            else
                mx = box[1] + (box[2] - box[1]) / 2
                my = box[3] + (box[4] - box[3]) / 2
                push!(lob, [box[1], mx, my, box[4]])
                push!(lob, [mx, box[2], my, box[4]])
                push!(lob, [box[1], mx, box[3], my])
                push!(lob, [mx, box[2], box[3], my])
            end
        end
    end
    sols
end

"""
    solveMilne(h1, h2, sel = 1; x = :x, y = :y, bound = :maple) -> (boxes, times)

Isolate the real solutions of `h1 = h2 = 0`.  `boxes` is a list of
`[a, b, c, d]` meaning one real solution in `[a, b] x [c, d]`; `times` holds the
timings (volume function, initial box, PRS, subdivision, total) in seconds,
like the five numbers returned by the Maple version.  `bound = :cauchy` uses a
guaranteed root bound for the initial box (see [`MaxBoundRoots`](@ref)).
"""
function solveMilne(h1, h2, sel::Integer = 1; x::Symbol = :x, y::Symbol = :y, bound::Symbol = :maple)
    cite("DBLP:journals/jsc/BriandR09")   # Milne's volume function
    u, t, s = _fresh(:u, h1, h2), _fresh(:t, h1, h2), _fresh(:s, h1, h2)
    time1 = time()
    S0, S1 = computeVF(h1, h2; x, y, u, t, s)
    time2 = time()
    bbox = computeInitialBox(h1, h2; x, y, bound)
    time3 = time()
    M = computePRS(S0, S1, sel; u)
    time4 = time()
    sols = subdiv2(M, bbox; t, s)
    time5 = time()
    return sols, (time2 - time1, time3 - time2, time4 - time3, time5 - time4, time5 - time1)
end

# auxiliary variable names that do not clash with those of h1, h2
function _fresh(base::Symbol, h1, h2)
    used = union(vars(MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(h1)),
                 vars(MultivariatePolynomial{Nemo.QQMPolyRingElem,Algebra.QQ}(h2)))
    v = base
    k = 0
    while v in used
        k += 1
        v = Symbol(base, "_", k)
    end
    v
end
