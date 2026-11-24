# Exact rational intervals and boxes. Part of alcyon.Arithmetic.
# Authors and origin:
#  - the SLV port (Julia port of the Maple library SLV; original author not recorded in its
#    source files; ported 2026 for alcyon), src/intervals.jl (this file, moved with git mv):
#    Interval, its arithmetic, ieval and sgn_intvl (Maple INTERVALs.mpl / IntervalPow.mpl).
#  - Christina Katsamaki, PTOPO (Julia port 2026): Box2D (Maple submodule Box2D), moved here
#    from packages/Geometry/PTOPO in consolidation step 2 (2026), which also made ieval work on
#    the polynomial types of alcyon and added `evaluate` at intervals, `in`, `width`, `midpoint`.
#
# The Maple files INTERVALs.mpl and IntervalPow.mpl patch Maple's `evalr` (range arithmetic,
# with exact powers of intervals). Only the polynomial part (+, -, *, integer powers) is
# needed by SLV and is ported here; the transcendental functions of INTERVALs.mpl are not.

"""Closed interval [lo, hi] with exact rational endpoints (Maple `INTERVAL(lo..hi)`)."""
struct Interval
    lo::Rational{BigInt}
    hi::Rational{BigInt}
    Interval(lo, hi) = (l = Rational{BigInt}(lo); h = Rational{BigInt}(hi); l <= h ? new(l, h) : new(h, l))
end
Interval(x) = Interval(x, x)
Base.:(==)(a::Interval, b::Interval) = a.lo == b.lo && a.hi == b.hi
Base.show(io::IO, a::Interval) = print(io, "[", a.lo, ", ", a.hi, "]")
Base.in(x::Real, a::Interval) = a.lo <= x <= a.hi
"""    width(I) -- the length `hi - lo` of an `Interval`"""
width(a::Interval) = a.hi - a.lo
"""    midpoint(I) -- the midpoint `(lo + hi) / 2` of an `Interval` (exact rational)"""
midpoint(a::Interval) = (a.lo + a.hi) / 2

Base.:+(a::Interval, b::Interval) = Interval(a.lo + b.lo, a.hi + b.hi)
Base.:-(a::Interval) = Interval(-a.hi, -a.lo)
Base.:-(a::Interval, b::Interval) = a + (-b)
function Base.:*(a::Interval, b::Interval)
    t = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
    Interval(minimum(t), maximum(t))
end
Base.:*(c::Number, a::Interval) = Interval(c) * a
Base.:*(a::Interval, c::Number) = Interval(c) * a
Base.:+(c::Number, a::Interval) = Interval(c) + a
Base.:+(a::Interval, c::Number) = Interval(c) + a
Base.zero(::Interval) = Interval(0)
Base.one(::Interval) = Interval(1)
Base.zero(::Type{Interval}) = Interval(0)
Base.one(::Type{Interval}) = Interval(1)

"""Exact power of an interval (`evalr/pow` of IntervalPow.mpl): even powers of an
interval containing 0 start at 0."""
function Base.:^(a::Interval, n::Integer)
    n == 0 && return Interval(1)
    if isodd(n) || a.lo >= 0
        return Interval(a.lo^n, a.hi^n)
    elseif a.hi <= 0
        return Interval(a.hi^n, a.lo^n)
    else
        return Interval(0, max(a.lo^n, a.hi^n))
    end
end

"""
    ieval(p, vals::Dict{Symbol,Interval})
    ieval(u::UnivariatePolynomial, I::Interval)

Interval evaluation of a polynomial (term by term, as `evalr` does on the expanded
polynomial). The result contains the range of `p` on the box. Also `evaluate(p, I)`.
"""
function ieval(p::MultivariatePolynomial, vals::Dict{Symbol,Interval})
    sv = AA.symbols(parent(p.p))
    r = Interval(0)
    for (c, e) in zip(AA.coefficients(p.p), AA.exponent_vectors(p.p))
        t = Interval(Rational{BigInt}(c))
        for (i, k) in enumerate(e)
            k == 0 && continue
            t = t * (vals[sv[i]]^k)
        end
        r = r + t
    end
    r
end
function ieval(p::UnivariatePolynomial, I::Interval)
    r = Interval(0)
    for (k, c) in enumerate(coefficients(p))
        iszero(c) && continue
        r = r + c * I^(k - 1)
    end
    r
end
Polynomials.evaluate(u::UnivariatePolynomial, I::Interval) = ieval(u, I)
Polynomials.evaluate(p::MultivariatePolynomial, vals::Dict{Symbol,Interval}) = ieval(p, vals)

"""    sgn_intvl(I) -> -1, 0, 1, or -2 if the interval contains 0 in its interior."""
function sgn_intvl(J::Interval)
    J.lo == J.hi && return Int(sign(J.lo))
    J.lo >= 0 && return 1
    J.hi <= 0 && return -1
    return -2
end

"""
    Box2D(left, right, bottom, top)
    Box2D([a, b, c, d])

An axis-aligned box `[left, right] × [bottom, top]` with exact rational coordinates (PTOPO's
Maple submodule Box2D). `Box2D(v)` reads Milne's `[a, b, c, d]` boxes; `intervals(B)` gives
the two `Interval`s.
"""
struct Box2D
    left::Rational{BigInt}
    right::Rational{BigInt}
    bottom::Rational{BigInt}
    top::Rational{BigInt}
end
Box2D(v::AbstractVector) = (length(v) == 4 || throw(ArgumentError("a box needs 4 coordinates")); Box2D(v...))
Box2D(I::Interval, J::Interval) = Box2D(I.lo, I.hi, J.lo, J.hi)
Base.:(==)(a::Box2D, b::Box2D) = a.left == b.left && a.right == b.right && a.bottom == b.bottom && a.top == b.top
"""    intervals(B::Box2D) -> (I, J) -- the two `Interval`s `[left, right]` and `[bottom, top]` of a box"""
intervals(B::Box2D) = (Interval(B.left, B.right), Interval(B.bottom, B.top))
Base.in(p, B::Box2D) = B.left <= p[1] <= B.right && B.bottom <= p[2] <= B.top
"""    coordinates(B) -- [left, right, bottom, top] (Milne's box format)"""
coordinates(B::Box2D) = [B.left, B.right, B.bottom, B.top]
