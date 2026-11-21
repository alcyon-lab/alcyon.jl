# Generating functions of polyhedra given as sums of simplicial cone terms (a Brion / Barvinok
# decomposition), as alcyon.Algebra.RationalGeneratingFunctions.
#
# Part of alcyon.Combinatorics (module file packages/Combinatorics/Combinatorics.jl).
# Authors and origin:
#  - Betsani (git name; the email suggests Eugenia Betsani) and Zafeirakis Zafeirakopoulos,
#    GFPolyhedraArithmetic (https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic):
#    deprecated/Blackboxes.jl (in archive/deprecated/ until the clean-up of 2026, which removed
#    archive/; the file remains in the history): cone_sum (here returning a
#    RationalGeneratingFunction instead of a closure).
#  - Consolidation step 4 (2026): this file also held Brion's theorem for polytopes
#    (generating_function(P), tangent_cones, hypercube_generating_function, hypercube_brion)
#    and the simplification by sparse interpolation (count_monomials, laurent_polynomial,
#    native_simplify_count). Since the concept-placement pass (2026) the former are in
#    alcyon.Geometry (polytopes.jl, lattice_points.jl: the user's decision, they are functions of
#    a polytope) and the latter in alcyon.Algebra (rational_function_simplification.jl);
#    alcyon.Combinatorics re-exports them (Combinatorics.jl).

export cone_sum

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
