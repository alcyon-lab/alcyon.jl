# Julia port of SLV (Maple library for real algebraic numbers); original author not recorded in the source files.
# Source: rootof.mpl from https://github.com/zafeirakopoulos/milne and https://github.com/zafeirakopoulos/PTOPO. Ported 2026-11-20.
#
# rootof.jl -- the data structure for real algebraic numbers (Maple `rootof` module).

"""
    RootOf

A real algebraic number represented by a square-free polynomial with integer
coefficients and an isolating interval `J = [J[1], J[2]]` (Maple `rootof`).

Fields (as in the Maple module): `XX` (variable), `poly` (dense ascending
coefficients), `J` (current isolating interval, refined in place), `sJ` (the
first isolating interval, never refined), `mult` (multiplicity in the original
polynomial), `other` (label used by PTOPO), `sgnL` (sign of `poly` at `J[1]`).
If `J[1] == J[2]` the number is rational and equal to `J[1]`.
"""
mutable struct RootOf
    XX::Symbol
    poly::UPoly
    J::Vector{QQ}
    sJ::Vector{QQ}
    mult::Int
    other::String
    sgnL::Int
end

"""    rootof(poly, interval, multiplicity) -> RootOf
Constructor (Maple `rootof`).  `poly` is a univariate `MPoly` (or dense
coefficients plus a variable)."""
function rootof(poly::MPoly, interval, multiplicity::Integer = 1)
    vs = vars(poly)
    length(vs) == 1 || error("rootof: needs a univariate polynomial")
    rootof(to_dense(poly, vs[1]), vs[1], interval, multiplicity)
end
function rootof(p::UPoly, XX::Symbol, interval, multiplicity::Integer = 1)
    p = uprim(p)
    J = QQ[interval[1], interval[2]]
    if udeg(p) == 1
        ta = -p[1] / p[2]
        J = QQ[ta, ta]
    end
    sgnL = J[1] == J[2] ? 0 : Int(usign(p, J[1]))
    RootOf(XX, p, J, copy(J), multiplicity, "", sgnL)
end

get_poly(a::RootOf) = from_dense(a.poly, a.XX)
get_multiplicity(a::RootOf) = a.mult
get_degree(a::RootOf) = udeg(a.poly)
get_interval(a::RootOf) = copy(a.J)
get_left(a::RootOf) = a.J[1]
get_right(a::RootOf) = a.J[2]
get_midpoint(a::RootOf) = (a.J[1] + a.J[2]) / 2
get_approximation(a::RootOf) = Float64(get_midpoint(a))
get_sgn_left(a::RootOf) = a.sgnL
get_sgn_right(a::RootOf) = -a.sgnL
"""Sign of the derivative of the defining polynomial at the root ( = -sign at left endpoint)."""
get_sgn_deriv(a::RootOf) = -a.sgnL
set_var!(a::RootOf, v::Symbol) = (a.XX = v; a)
is_rational(a::RootOf) = a.J[1] == a.J[2]

"""Bisect the isolating interval once.  (Difference from Maple: if the midpoint is
a root, the number is rational and the interval collapses to that point.)"""
function refine_once!(a::RootOf)
    is_rational(a) && return a
    m = get_midpoint(a)
    fm = usign(a.poly, m)
    if fm == 0
        a.J = QQ[m, m]
    elseif fm * a.sgnL < 0
        a.J = QQ[a.J[1], m]
    else
        a.J = QQ[m, a.J[2]]
    end
    a
end
function refine!(a::RootOf, nb::Integer = 1)
    for _ in 1:nb
        refine_once!(a)
    end
    a
end

function display(io::IO, a::RootOf)
    println(io, "< ", from_dense(a.poly, a.XX), ", [", a.J[1], ", ", a.J[2], "], ",
            round(get_approximation(a); digits = 10), " >  mult=", a.mult)
end
display(a::RootOf) = display(stdout, a)

Base.show(io::IO, a::RootOf) = print(io, "RootOf(", from_dense(a.poly, a.XX), ", [", a.J[1], ", ", a.J[2], "] ≈ ",
                                       round(get_approximation(a); sigdigits = 10), ")")

copy_rootof(a::RootOf) = RootOf(a.XX, copy(a.poly), copy(a.J), copy(a.sJ), a.mult, a.other, a.sgnL)
