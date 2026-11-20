# Lattice points of polytopes: enumeration and counting.
#
# Part of alcyon.Combinatorics (module file packages/Combinatorics/Combinatorics.jl).
# Authors and origin:
#  - Betsani and Zafeirakis Zafeirakopoulos, GFPolyhedraArithmetic: the brute-force scan of a
#    box (`latte_hpolytope` and `simplex` of deprecated/LatteExamples.jl and
#    deprecated/Blackboxes.jl, now in archive/deprecated/), the ground truth of their
#    benchmarks.
#  - Consolidation step 4 (2026): lattice_points / count_lattice_points for alcyon's Polytope;
#    counting through the generating function (Brion, see generating_functions.jl) or by
#    black-box sparse interpolation.

export lattice_points, count_lattice_points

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
  full-dimensional polytopes) evaluated at 1 (`count_lattice_points(f)` of alcyon.Algebra);
* `:interpolation`: the number of monomials of that generating function, found by black-box
  sparse interpolation (`count_monomials`, Berlekamp–Massey), the method of
  GFPolyhedraArithmetic;
* `:enumeration`: `length(lattice_points(P))`.
"""
function count_lattice_points(P::Polytope; method::Symbol = :brion)
    method === :enumeration && return length(lattice_points(P))
    method === :brion && return count_lattice_points(generating_function(P))
    method === :interpolation && return count_monomials(generating_function(P))
    throw(ArgumentError("method must be :brion, :interpolation or :enumeration"))
end
