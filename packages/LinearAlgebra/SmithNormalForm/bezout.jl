# The extended euclidean algorithm (`bezout`). Part of the vendored SmithNormalForm.jl by Art (wildart),
# https://github.com/wildart/SmithNormalForm.jl, MIT License (see SmithNormalForm.jl and
# LICENSE.md); unchanged, moved from packages/SmithNormalForm/src/ in consolidation step 5.

"""
Calculates Bézout coefficients (see `gcdx`)
"""
function bezout(a::R, b::R) where {R}
    rev = a < b
    x, y = rev ? (a,b) : (b,a)

    s0, s1 = oneunit(R), zero(R)
    t0, t1 = zero(R), oneunit(R)

    while y != zero(R)
        q = div(x, y)
        x, y = y, x - y * q
        s0, s1 = s1, s0 - q * s1
        t0, t1 = t1, t0 - q * t1
    end

    s, t = rev ? (s0, t0) : (t0, s0)
    g = x

    if g == a
        s = one(R)
        t = zero(R)
    elseif g == -a
        s = -one(R)
        t = zero(R)
    end

    return s, t, g
end
