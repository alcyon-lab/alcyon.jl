# Lattice points of polytopes: their generating function (Brion's theorem), enumeration and
# counting.
#
# Part of alcyon.Geometry (module file src/Geometry/Geometry.jl). Until the
# concept-placement pass (2026) this file was packages/Combinatorics/lattice_points.jl (moved
# with git mv; the user's decision: the generating function and the lattice points of a
# polytope are Geometry, next to the generating functions of cones in cones.jl);
# alcyon.Combinatorics re-exports its names. Authors and origin:
#  - Betsani and Zafeirakis Zafeirakopoulos, GFPolyhedraArithmetic: the brute-force scan of a
#    box (`latte_hpolytope` and `simplex` of deprecated/LatteExamples.jl and
#    deprecated/Blackboxes.jl; in the history), the ground truth of their
#    benchmarks.
#  - Betsani and Zafeirakis Zafeirakopoulos, GFPolyhedraArithmetic, deprecated/Blackboxes.jl
#    (in packages/Combinatorics/archive/ until the clean-up of 2026; in the history):
#    hypercube_brion and the
#    hypercube's closed form (hypercube_generating_function), here returning
#    RationalGeneratingFunctions instead of closures.
#  - Consolidation step 4 (2026): lattice_points / count_lattice_points for alcyon's Polytope;
#    counting through the generating function (Brion's theorem, generating_function(P), on the
#    tangent cones of polytopes.jl and the cone generating functions of cones.jl, from
#    İsmail Tapan's Polyhedral Omega implementation) or by black-box sparse interpolation (alcyon.Algebra.count_monomials);
#    count_lattice_points(f) of a RationalGeneratingFunction (in alcyon.Algebra until the
#    concept-placement pass).

export lattice_points, count_lattice_points, hypercube_generating_function, hypercube_brion

# from src/Combinatorics/generating_functions.jl (concept-placement pass, 2026):
# generating_function(P) (consolidation step 4), hypercube_generating_function and
# hypercube_brion (Betsani and Zafeirakis Zafeirakopoulos, GFPolyhedraArithmetic)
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

# from src/Algebra/rational_functions.jl (concept-placement pass, 2026: the lattice-point
# count of a generating function goes with the count of a polytope), consolidation step 4
"""
    count_lattice_points(f::RationalGeneratingFunction)

`f` evaluated at `(1, …, 1)` (a limit: every term has a pole there): the number of lattice
points of the polytope whose generating function is `f` (more generally the sum of the
coefficients of the Laurent polynomial `f`). An integer value is returned as a `BigInt`. A
`DomainError` is thrown when `f` has a pole at 1 (an unbounded polyhedron).
"""
function count_lattice_points(f::RationalGeneratingFunction)
    v = evaluate(f, ones(Rational{BigInt}, nvars(f)))
    return v isa Rational && isinteger(v) ? numerator(v) : v
end


"""
    lattice_points(P::Polytope) -> Vector{Vector{Int}}

The integer points of the polytope `P`, by scanning the integer points of its bounding box
(exact test `x in P`); only for small polytopes. (The ground truth of GFPolyhedraArithmetic's
benchmarks was computed the same way.)
"""
function lattice_points(P::Polytope)
    V = vertices(P)
    isempty(V) && return Vector{Int}[]
    n = length(first(V))
    lo = [ceil(BigInt, minimum(v[j] for v in V)) for j in 1:n]
    hi = [floor(BigInt, maximum(v[j] for v in V)) for j in 1:n]
    pts = Vector{Int}[]
    any(lo .> hi) && return pts
    for t in Iterators.product((lo[j]:hi[j] for j in 1:n)...)
        x = Int[Int(c) for c in t]
        x in P && push!(pts, x)
    end
    return pts
end

"""
    count_lattice_points(P::Polytope; method = :brion)

The number of integer points of the polytope `P`:
* `:brion`: the generating function of `P` (Brion's theorem, `generating_function(P)`, simple
  full-dimensional polytopes) evaluated at 1 (`count_lattice_points(f)`);
* `:interpolation`: the number of monomials of that generating function, found by black-box
  sparse interpolation (`alcyon.Algebra.count_monomials`, Berlekamp–Massey), the method of
  GFPolyhedraArithmetic;
* `:enumeration`: `length(lattice_points(P))`.
"""
function count_lattice_points(P::Polytope; method::Symbol = :brion)
    method === :enumeration && return length(lattice_points(P))
    method === :brion && return count_lattice_points(generating_function(P))
    method === :interpolation && return count_monomials(generating_function(P))
    throw(ArgumentError("method must be :brion, :interpolation or :enumeration"))
end
