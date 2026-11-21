# Simplification of a rational function that is a Laurent polynomial (e.g. the generating
# function of the lattice points of a polytope, a sum of rational terms with one monomial per
# lattice point) and counting of its monomials, by black-box sparse interpolation (Ben-Or–Tiwari,
# Berlekamp–Massey, alcyon.Algebra.Polynomials, sparse_interpolation.jl): evaluating the
# unsimplified sum is cheap, so it is a black box whose monomials sparse interpolation recovers
# -- the point of GFPolyhedraArithmetic. Also the baseline: reduction in Nemo's rational
# function field.
#
# Part of alcyon.Algebra (module file packages/Algebra/Algebra.jl), on RationalGeneratingFunction
# (rational_functions.jl). Concept-placement pass (2026): moved here from
# packages/Combinatorics/generating_functions.jl (count_monomials, laurent_polynomial,
# native_simplify_count) and packages/Combinatorics/latte.jl (load_rat_blackbox of a
# RationalGeneratingFunction); alcyon.Combinatorics re-exports them. Authors and origin:
#  - Betsani (git name; the email suggests Eugenia Betsani) and Zafeirakis Zafeirakopoulos,
#    GFPolyhedraArithmetic (https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic):
#    Benchmarks/RatParser.jl (load_rat_blackbox), Benchmarks/CubeBenchmarks.jl
#    (native_simplify_count), the black-box monomial counts of Code/Functions.jl (now
#    Polynomials/sparse_interpolation.jl), used by count_monomials and laurent_polynomial.
#  - Consolidation step 4 (2026): count_monomials, laurent_polynomial; everything on
#    RationalGeneratingFunction.

export count_monomials, laurent_polynomial, native_simplify_count, load_rat_blackbox

using ..Citation: cite       # the papers implemented here, cited inside the functions

# from packages/Combinatorics/latte.jl (load_rat_blackbox(f)), original authors Betsani and
# Zafeirakis Zafeirakopoulos (GFPolyhedraArithmetic, RatParser.jl)
"""
    load_rat_blackbox(f::RationalGeneratingFunction) -> (; honest, nvars)

The black box of a rational function for sparse interpolation: `honest(pt)` evaluates `f` at
`pt` (a Vector of Nemo.QQ-convertible values) in exact rational arithmetic (Nemo QQ, also at
poles of single terms, see `evaluate`), and `nvars` is its number of variables. From
GFPolyhedraArithmetic, RatParser.jl (Betsani, Zafeirakis Zafeirakopoulos), where it read a
LattE `.rat` file: that method, `load_rat_blackbox(path)`, is in alcyon.Combinatorics
(latte.jl).
"""
function load_rat_blackbox(f::RationalGeneratingFunction)
    honest(pt) = evaluate(f, Nemo.QQ.(pt))
    return (; honest, nvars = nvars(f))
end

# from packages/Combinatorics/generating_functions.jl (count_monomials, laurent_polynomial:
# consolidation step 4; native_simplify_count: Betsani and Zafeirakis Zafeirakopoulos,
# GFPolyhedraArithmetic, Benchmarks/CubeBenchmarks.jl)
"""
    count_monomials(f; zero_ = 4, method = number_of_monomials_bm_pol4)

The number of monomials of the Laurent polynomial `f` (e.g. the generating function of a
polytope, whose monomials are its lattice points), found by black-box sparse interpolation:
`f` is evaluated (exactly, in Nemo's QQ) at the powers of the first primes and the monomials are
counted by Berlekamp–Massey [DBLP:journals/tit/Massey69](@cite) with `zero_` consecutive zero
discrepancies (any of GFPolyhedraArithmetic's `number_of_monomials_bm_*` can be given as
`method`). This is the method of GFPolyhedraArithmetic (Betsani, Zafeirakis Zafeirakopoulos),
sparse interpolation in the sense of Ben-Or and Tiwari [DBLP:conf/stoc/Ben-OrT88](@cite).
"""
function count_monomials(f::RationalGeneratingFunction; zero_::Integer = 4,
                         method = Polynomials.number_of_monomials_bm_pol4)
    cite("DBLP:journals/tit/Massey69"); cite("DBLP:conf/stoc/Ben-OrT88")
    bb = load_rat_blackbox(f)
    return method(bb.honest, bb.nvars, zero_)[1]
end

"""
    laurent_polynomial(f; zero_ = 4) -> RationalGeneratingFunction

`f`, a Laurent polynomial given as a sum of rational functions (e.g. the generating function
of a polytope), simplified to a sum of monomials (a single term without denominator) by
black-box sparse interpolation (`ben_or_tiwari` of alcyon.Algebra.Polynomials; Laurent
exponents are recovered from rational values). (consolidation step 4)
"""
function laurent_polynomial(f::RationalGeneratingFunction; zero_::Integer = 4)
    cite("DBLP:conf/stoc/Ben-OrT88"); cite("DBLP:journals/tit/Massey69")   # sparse interpolation
    bb = load_rat_blackbox(f)
    terms = Polynomials.ben_or_tiwari(bb.honest, bb.nvars; zero_)
    C = all(isinteger, values(terms)) ? BigInt : Rational{BigInt}
    d = Dict{Vector{Int},C}(e => C(c) for (e, c) in terms)
    isempty(d) && return zero(f)
    return RationalGeneratingFunction(d; vars = f.vars)
end

"""
    native_simplify_count(f)

Julia/Nemo's built-in simplification: build `f`'s sum of rational-function terms as elements of
a `Nemo.rational_function_field`, letting `+` perform gcd-based cancellation automatically,
then count the monomials of the reduced numerator. This is the naive baseline the
interpolation-based algorithms are designed to outperform. From GFPolyhedraArithmetic,
Benchmarks/CubeBenchmarks.jl (on RatParser's RatFunction; here on a RationalGeneratingFunction,
with its coefficients).
"""
function native_simplify_count(f::RationalGeneratingFunction)
    K, xs = Nemo.rational_function_field(Nemo.QQ, ["x$(i)" for i in 0:nvars(f)-1])
    total = zero(K)
    for term in f.terms
        numval = sum(Nemo.QQ(Rational{BigInt}(c)) * prod(xs[j]^e[j] for j in 1:nvars(f); init = one(K))
                     for (e, c) in zip(term.exponents, term.coefficients))
        denval = prod((1 - prod(xs[j]^e[j] for j in 1:nvars(f); init = one(K)) for e in term.denominator); init = one(K))
        total += numval // denval
    end
    return length(Nemo.numerator(total))
end
