# İsmail Tapan, his Polyhedral Omega implementation (https://github.com/ismltpn/POGA), example.jl.
# Review of 2026: written for the standalone package; now on alcyon's API: Polyhedral Omega is
# `solve(S::LinearSystem{ZZ,NN}; output)` (alcyon.LinearAlgebra), with an objective
# `solve(S, f, values; output)` (alcyon.Optimization); the cones are alcyon.Geometry's (the
# upstream `Cone` is `PolyhedralCone`), the string of a cone is `expression_string` of its
# generating function (alcyon.Algebra). Runs in alcyon's environment:
#   test/jl.sh --project=. scripts/LinearAlgebra/polyhedral_omega_example.jl
# Heavy: the @benchmark sections run each computation many times (a full run took more than
# 15 minutes and 3.6 GB in 2026); run the parts you need.
using alcyon
using alcyon.LinearAlgebra: solve
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Algebra: ZZ, NN, expression_string
using alcyon.Geometry: PolyhedralCone, CombinationOfCones, MacmahonLifting, EliminateCoordinates,
    EnumerateFundamentalParallelepiped, generating_function
using alcyon.Arithmetic: Symbolic
const Value = Symbolic{alcyon.Algebra.QQ}   # the entries of the cones (alcyon.Symbolic.Value until 2026)

A = [
    [1 0 0 0]
    [-2 1 0 0]
    [0 -3 2 0]
    [0 0 -4 3]
];
b = [0, 0, 0, 0];
S = LinearSystem{ZZ,NN}(A, b);   # A x ≥ b, x ∈ ℕ^4

# Evaluation
using AbstractAlgebra: AbstractAlgebra, QQ, polynomial_ring
r = solve(S; output = :fraction);
q = polynomial_ring(QQ, ["q"])[1][1]
AbstractAlgebra.evaluate(r, [q, q, q, q])

r_as_str = solve(S; output = :string);

f = [10, 10, 10, 10];
r = solve(S, f, [1]; output = :string);   # integer optimization (alcyon.Optimization)
r = solve(S, f, [1]; output = :fraction);

println(r_as_str)

# the steps of the algorithm, on Value entries
Av = Matrix{Value}(A);
bv = Vector{Value}(b);

using BenchmarkTools

@benchmark (global macmahon_cone = MacmahonLifting(Av, bv))

@benchmark (global list_of_cones = EliminateCoordinates(macmahon_cone, size(b, 1)))

function EnumerateFundamentalParallelepipedOfAll(cc::CombinationOfCones)
    fpps = Dict{PolyhedralCone,Vector{Vector{Int}}}()
    for (cone, count) in cc.cones
        s_cone = PolyhedralCone{Number}(cone.rays, cone.apex, cone.openness, cone.sign)
        fpp = EnumerateFundamentalParallelepiped(s_cone)
        fpps[cone] = fpp
    end
    return fpps
end
@benchmark (global fpps_of_cones = EnumerateFundamentalParallelepipedOfAll(list_of_cones))

function ComputeRationalFunctionOfAll(cc::CombinationOfCones, fpps::Dict{PolyhedralCone,Vector{Vector{Int}}})
    r_str = ""
    for (cone, count) in cc.cones
        s_cone = PolyhedralCone{Number}(cone.rays, cone.apex, cone.openness, cone.sign)
        cone_rf_str = expression_string(generating_function(s_cone, fpps[cone]))
        if count != 1
            cone_rf_str = "($(count)*($(cone_rf_str)))"
        end
        if (length(r_str) > 0)
            r_str = r_str * " + " * cone_rf_str
        else
            r_str = cone_rf_str
        end
    end
    return r_str
end
@benchmark (global r = ComputeRationalFunctionOfAll(list_of_cones, fpps_of_cones))


@benchmark solve(S; output = :cones)
@benchmark solve(S, f, [1, 2, 3, 4]; output = :cones)
