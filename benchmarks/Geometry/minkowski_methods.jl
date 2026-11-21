# The methods of the Minkowski decomposition and of the chamber complex on the larger examples
# that the root test suite leaves out (they take too long there): every method of
# `minkowski_decomposition` on the 10-dimensional polytope "10d12m" of
# packages/Geometry/test/minkowski_decomposition.jl (its summands are compared with the default
# method's, up to translation, and their sum with P), and `chamber_complex(A; method = :subsets)`
# (XLVII-47; it visits up to 2^C(m, d) subsets of basis cones) against the default walk on a
# pentagon. Prints the times. Standalone script, not loaded by alcyon (clean-up of 2026, with the
# port of XLVII-47's alternatives, then packages/Geometry/minkowski_alternatives.jl, since folded
# into type_cones.jl and chamber_complex.jl). Run in alcyon's environment, from the repository
# root:
#   test/jl.sh --project=. packages/Geometry/benchmarks/minkowski_methods.jl
using alcyon
const G = alcyon.Geometry

canon(S) = (V = G.vertices(S); m = minimum(V); sort([v - m for v in V]))

A10 = [-1 -1 -1 -1 -1 -1 -1 -1 9 -1; -1 -1 -1 -1 -1 -1 -1 -1 -1 9; -1 -1 -1 -1 -1 -1 -1 9 -1 -1;
       -1 -1 -1 -1 -1 -1 9 -1 -1 -1; -1 -1 -1 -1 -1 9 -1 -1 -1 -1; -1 -1 -1 -1 9 -1 -1 -1 -1 -1;
       -1 -1 -1 9 -1 -1 -1 -1 -1 -1; -1 -1 9 -1 -1 -1 -1 -1 -1 -1; -1 9 -1 -1 -1 -1 -1 -1 -1 -1;
       9 -1 -1 -1 -1 -1 -1 -1 -1 -1; 1 1 1 1 1 1 1 1 1 1; -1 -1 -1 -1 -1 -1 -1 -1 -1 -1]
b10 = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -1, 11]
P = G.Polytope(A10, b10)
base = nothing
for method in (:type_cone, :normal_fan, :chamber)
    t = @elapsed S = sort(canon.(G.indecomposable_summands(P; method)))
    global base = something(base, S)
    D = G.minkowski_decomposition(P; method)
    println("10d12m  method = ", rpad(repr(method), 12), length(S), " indecomposable summands, ",
            "same as :type_cone: ", S == base, ", sum == P: ", sum(D) == P, "  (", round(t; digits = 1), " s)")
end

A = [-1 0; 0 -1; 1 0; 0 1; 1 1]    # a square with a cut corner
for method in (:walk, :subsets)
    t = @elapsed cc = G.chamber_complex(A; method)
    println("pentagon chamber complex, method = ", rpad(repr(method), 10), "dimensions of the cells ",
            sort(G.dim.(cc)), "  (", round(t; digits = 1), " s)")
end
