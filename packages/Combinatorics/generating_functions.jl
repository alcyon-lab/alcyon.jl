# Generating functions of the lattice points of polyhedra: Brion's theorem (the signed sum of
# the generating functions of the tangent cones at the vertices), sums of cone generating
# functions, and their simplification / lattice-point counting by black-box sparse
# interpolation (Ben-Or–Tiwari, Berlekamp–Massey) -- the point of GFPolyhedraArithmetic: the
# generating function of a polytope is a (Laurent) polynomial with one monomial per lattice
# point, given as an unsimplified sum of rational functions; evaluating that sum is cheap, so it
# is a black box whose monomials sparse interpolation recovers.
#
# Part of alcyon.Combinatorics (module file packages/Combinatorics/Combinatorics.jl).
# Authors and origin:
#  - Betsani (git name; the email suggests Eugenia Betsani) and Zafeirakis Zafeirakopoulos,
#    GFPolyhedraArithmetic (https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic):
#      * deprecated/Blackboxes.jl (now archive/deprecated/Blackboxes.jl): hypercube,
#        hypercube_brion, cone_sum (here returning RationalGeneratingFunctions instead of
#        closures);
#      * Benchmarks/CubeBenchmarks.jl (now benchmarks/cube_benchmarks.jl): native_simplify_count;
#      * the black-box monomial counts of Code/Functions.jl (now
#        alcyon.Algebra.Polynomials, sparse_interpolation.jl), used by count_monomials and
#        laurent_polynomial.
#  - İsmail Tapan, POGA: the generating functions of simplicial cones
#    (`generating_function(cone)` of alcyon.Geometry, cones.jl).
#  - Consolidation step 4 (2026): generating_function(P::Polytope) (Brion), tangent_cones,
#    count_monomials, laurent_polynomial; everything on alcyon's PolyhedralCone and
#    RationalGeneratingFunction.

export tangent_cones, hypercube_generating_function, hypercube_brion, cone_sum, count_monomials,
    laurent_polynomial, native_simplify_count

function _primitive(v::AbstractVector)
    q = Rational{BigInt}.(v)
    l = reduce(lcm, denominator.(q); init = one(BigInt))
    z = numerator.(q .* l)
    g = reduce(gcd, z; init = zero(BigInt))
    return Int.(iszero(g) ? z : z .÷ g)
end

"""
    tangent_cones(P::Polytope) -> Vector{PolyhedralCone}

The tangent cones `v + cone(edge directions)` at the vertices `v` of a full-dimensional simple
polytope `P` (`A x ≤ b` with exactly `n` tight inequalities at each vertex): simplicial cones
whose rays are the columns of `-A_I^{-1}` (`I` the tight inequalities), made primitive.
Non-simple vertices would need a triangulation of the tangent cone, which is not implemented
(an `ArgumentError`). (consolidation step 4)
"""
function tangent_cones(P::Polytope)
    C, _ = equations(P)
    size(C, 1) == 0 || throw(ArgumentError("the polytope is not full-dimensional (it has equations)"))
    A, b = inequalities(P)
    n = size(A, 2)
    Aq = Rational{BigInt}.(A); bq = Rational{BigInt}.(b)
    cones = PolyhedralCone[]
    for v in vertices(P)
        vq = Rational{BigInt}.(v)
        I = [i for i in axes(Aq, 1) if Aq[i, :]' * vq == bq[i]]
        length(I) == n || throw(ArgumentError(
            "the vertex $v is not simple ($(length(I)) tight inequalities in dimension $n): " *
            "its tangent cone is not simplicial (triangulations are not implemented)"))
        R = -inv(Aq[I, :])
        rays = [_primitive(R[:, j]) for j in 1:n]
        apex = all(isinteger, vq) ? Int.(vq) : vq
        push!(cones, PolyhedralCone(rays, apex))
    end
    return cones
end

"""
    generating_function(P::Polytope) -> RationalGeneratingFunction

The generating function `Σ_{x ∈ P ∩ Z^n} x^x` of the lattice points of a full-dimensional simple
polytope, as the sum of the generating functions of its tangent cones (Brion's theorem; the
poles cancel in the sum). `count_lattice_points` of it is the number of lattice points.
(consolidation step 4)
"""
function generating_function(P::Polytope)
    gfs = [generating_function(c) for c in tangent_cones(P)]
    isempty(gfs) && return RationalGeneratingFunction{Int}(ambient_dimension(P))
    return sum(gfs)
end

"""
    hypercube_generating_function(Ns) -> RationalGeneratingFunction

The generating function of the box `[0, N_1] × … × [0, N_n]` as the product of the
one-dimensional ones `(1 - x_i^{N_i+1}) / (1 - x_i)` (closed form of GFPolyhedraArithmetic's
`hypercube`, deprecated/Blackboxes.jl).
"""
function hypercube_generating_function(Ns::AbstractVector{<:Integer})
    n = length(Ns)
    e(i, k) = [j == i ? k : 0 for j in 1:n]
    fs = [RationalGeneratingFunction([RationalTerm{Int}([e(i, 0), e(i, Ns[i] + 1)], [1, -1], [e(i, 1)])])
          for i in 1:n]
    return reduce(*, fs)
end

"""
    hypercube_brion(Ns) -> RationalGeneratingFunction

The generating function of the box `[0, N_1] × … × [0, N_n]` as the Brion sum over the `2^n`
vertex tangent cones: `Σ_v x^v / Π_i (1 - x_i^{±1})` (`+1` where `v_i = 0`). Each tangent cone
contributes a genuine rational term; the poles cancel in the sum. From GFPolyhedraArithmetic,
deprecated/Blackboxes.jl (`hypercube_brion`, which returned a black box `honest(pt)`; see
`load_rat_blackbox(f)` for that).
"""
function hypercube_brion(Ns::AbstractVector{<:Integer})
    n = length(Ns)
    corners = collect(Iterators.product([[0, N] for N in Ns]...))
    terms = RationalTerm{Int}[]
    for v in corners
        signs = [v[i] == 0 ? 1 : -1 for i in 1:n]
        den = [[j == i ? signs[i] : 0 for j in 1:n] for i in 1:n]
        push!(terms, RationalTerm{Int}([collect(v)], [1], den))
    end
    return RationalGeneratingFunction(terms)
end

"""
    cone_sum(pieces, nvars) -> RationalGeneratingFunction

A rational generating function given as a sum of simplicial cone terms (as produced by a Brion
decomposition of a general polyhedron), each piece a NamedTuple `(apex, rays)` (optionally
`coeff`) meaning `coeff * x^apex / Π_i (1 - x^{rays[i,:]})` (`rays` a matrix, one ray per row).
From GFPolyhedraArithmetic, deprecated/Blackboxes.jl (which returned a black box and a common
denominator `Q`).
"""
function cone_sum(pieces, nvars::Integer)
    terms = [RationalTerm{Int}([collect(pc.apex)], [hasproperty(pc, :coeff) ? pc.coeff : 1],
                               [pc.rays[i, :] for i in 1:size(pc.rays, 1)]) for pc in pieces]
    return RationalGeneratingFunction{Int}(terms; vars = default_variables(nvars))
end

# --- simplification by sparse interpolation ---------------------------------------------------
using ..Citation: cite       # the papers implemented here, cited inside the functions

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
