# Bounds on the roots of univariate polynomials. Part of alcyon.Algebra.Polynomials.
# Authors and origin (reorganization by concept: one implementation of each bound, which had
# up to three copies in two modules):
#  - h sabri, RootIsolation (julia/src/PolynomialUtility/PolynomialUtility.jl, later
#    packages/Algebra/Polynomials/RootIsolation/polynomial_utility.jl): the Kioustelidis bound
#    (Kioustelidis_Float), the Cauchy bounds (cauchyI_Float, cauchyII_Float) and the bounds of
#    the positive roots (PLB, PUB). Their copies in src/Arithmetic/continued_fractions.jl
#    (_kioustelidis, _cauchyII, _cf_bounds; consolidation step 2) are removed; the names of
#    PolynomialUtility remain as wrappers (alias module RootIsolationBranch.PolynomialUtility,
#    compat.jl), which also accept Polynomials.jl polynomials.
#  - the SLV port (original Maple author not recorded), src/upoly.jl, later
#    src/Algebra/Polynomials/RootIsolation/descartes.jl: root_bound (the Cauchy bound
#    rounded up to a power of 2), here built on cauchy_bound. The Cauchy bound of the Milne
#    port's MaxBoundRoots(p; bound = :cauchy) (RootIsolation/milne.jl) is cauchy_bound too.
# Loaded in the first stage of alcyon.Algebra.Polynomials, so that alcyon.Arithmetic and
# alcyon.Algebra.Polynomials.RootIsolation both see it.

using ...Citation: cite      # the papers implemented here, cited inside the functions

# the coefficients of u divided by its leading coefficient (exact)
_monic_coefficients(u::UnivariatePolynomial) = (cs = coefficients(u); [c / cs[end] for c in cs])

"""
    cauchy_bound(u) -> Rational{BigInt}

The Cauchy bound `1 + max_i |c_i / c_n|` of the univariate polynomial `u = Σ c_i x^i` of
degree `n`: every complex root `z` of `u` has `|z| < cauchy_bound(u)` (1 for a constant).
Exact. (h sabri's `cauchyI_Float` is this bound as a `BigFloat`; the Milne port's
`MaxBoundRoots(p; bound = :cauchy)` is this bound.)
"""
function cauchy_bound(u::UnivariatePolynomial)
    cs = _monic_coefficients(u)
    return 1 + maximum((abs(Rational{BigInt}(c)) for c in cs[1:end-1]); init = zero(Rational{BigInt}))
end

"""
    cauchy_bound_II(u) -> BigFloat

The bound `max_j (n |c_j / c_n|)^(1/(n-j))` on the absolute values of the complex roots of
the univariate polynomial `u = Σ c_i x^i` of degree `n` (h sabri's `cauchyII_Float`),
computed in `BigFloat`.
"""
function cauchy_bound_II(u::UnivariatePolynomial)
    cs = _monic_coefficients(u)
    n = length(cs) - 1
    m = BigFloat(0)
    for j in 0:n-1
        v = (n * abs(BigFloat(cs[j+1])))^(1 / (n - j))
        m < v && (m = v)
    end
    return m
end

"""
    kioustelidis_bound(u) -> BigFloat

Kioustelidis' bound `2 max { |c_{n-k} / c_n|^(1/k) : c_{n-k} / c_n < 0 }` on the positive
roots of the univariate polynomial `u = Σ c_i x^i` of degree `n` (0 if the monic polynomial
has no negative coefficient, hence no positive root), in `BigFloat`; h sabri's
`Kioustelidis_Float`.
"""
function kioustelidis_bound(u::UnivariatePolynomial)
    cs = _monic_coefficients(u)
    n = length(cs) - 1
    m = BigFloat(0)
    for k in 1:n
        c = cs[(n-k)+1]
        if c < 0
            v = abs(BigFloat(c))^(1 / k)
            m < v && (m = v)
        end
    end
    return BigFloat(2 * m)
end

"""
    positive_root_bounds(u) -> (lower::BigInt, upper::BigInt)

Integer bounds `lower <= r <= upper` for the positive roots `r` of the univariate polynomial
`u` (h sabri's `PLB` and `PUB`, used by the continued fraction method): `upper` is the
Kioustelidis bound of `u` rounded up, `lower` the reciprocal of the Kioustelidis bound
(or, if that is 0, of the second Cauchy bound) of `reversal(u)`, rounded down.
"""
function positive_root_bounds(u::UnivariatePolynomial)
    cite("DBLP:conf/casc/AkritasSV07")   # the bounds of the continued fractions (VAS) method
    rev = reversal(u)
    ub_rev = kioustelidis_bound(rev)
    ub_rev == 0 && (ub_rev = cauchy_bound_II(rev))
    return floor(BigInt, 1 / ub_rev), ceil(BigInt, kioustelidis_bound(u))
end

"""
    root_bound(p) -> Rational{BigInt}

The smallest power of two strictly bigger than the [`cauchy_bound`](@ref) of `p`, hence
strictly bigger than the absolute value of every root (the initial interval
`(-root_bound(p), root_bound(p))` of the Descartes and Sturm isolation; SLV port).
"""
function root_bound(p::UnivariatePolynomial)
    # from src/Algebra/Polynomials/RootIsolation/descartes.jl (root_bound, the SLV port),
    # moved here in the reorganization by concept; the Cauchy bound is cauchy_bound
    B = cauchy_bound(p)
    k = 0
    while big(2)^k <= B
        k += 1
    end
    Rational{BigInt}(big(2)^k)
end
