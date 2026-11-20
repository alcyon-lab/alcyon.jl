# Julia port of SLV (Maple library for real algebraic numbers); original author not recorded in the source files.
# Source: INTERVALs.mpl / IntervalPow.mpl from https://github.com/zafeirakopoulos/milne and https://github.com/zafeirakopoulos/PTOPO. Ported 2026-11-20.
#
# intervals.jl -- exact rational interval arithmetic.  The Maple files INTERVALs.mpl
# and IntervalPow.mpl patch Maple's `evalr` (range arithmetic, with exact powers of
# intervals).  Only the polynomial part (+, -, *, integer powers) is needed by SLV
# and is ported here; the transcendental functions of INTERVALs.mpl are not.

"""Closed interval [lo, hi] with exact rational endpoints (Maple `INTERVAL(lo..hi)`)."""
struct Interval
    lo::QQ
    hi::QQ
    Interval(lo, hi) = (l = QQ(lo); h = QQ(hi); l <= h ? new(l, h) : new(h, l))
end
Interval(x) = Interval(x, x)
Base.:(==)(a::Interval, b::Interval) = a.lo == b.lo && a.hi == b.hi

Base.:+(a::Interval, b::Interval) = Interval(a.lo + b.lo, a.hi + b.hi)
Base.:-(a::Interval) = Interval(-a.hi, -a.lo)
Base.:-(a::Interval, b::Interval) = a + (-b)
function Base.:*(a::Interval, b::Interval)
    t = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
    Interval(minimum(t), maximum(t))
end
Base.:*(c::Number, a::Interval) = Interval(c) * a
Base.:+(c::Number, a::Interval) = Interval(c) + a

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

"""Interval evaluation of a polynomial (term by term, as `evalr` does on the
expanded polynomial).  `vals` maps variables to Intervals."""
function ieval(p::MPoly, vals::Dict{Symbol,Interval})
    r = Interval(0)
    for (e, c) in p.terms
        t = Interval(c)
        for (i, k) in enumerate(e)
            k == 0 && continue
            t = t * (vals[_VARS[i]]^k)
        end
        r = r + t
    end
    r
end
function ieval(p::UPoly, I::Interval)
    r = Interval(0)
    for (k, c) in enumerate(p)
        iszero(c) && continue
        r = r + c * I^(k - 1)
    end
    r
end

"""    sgn_intvl(I) -> -1, 0, 1, or -2 if the interval contains 0 in its interior."""
function sgn_intvl(J::Interval)
    J.lo == J.hi && return Int(sign(J.lo))
    J.lo >= 0 && return 1
    J.hi <= 0 && return -1
    return -2
end
