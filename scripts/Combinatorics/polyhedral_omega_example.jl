# İsmail Tapan, POGA (https://github.com/ismltpn/POGA), example.jl.
# Review of 2026: written for the standalone POGA package (`using POGA`); now on alcyon's API
# (Polyhedral Omega in alcyon.Combinatorics, the cones in alcyon.Geometry, POGA's `Cone` is
# `PolyhedralCone`, `rf_as_string = true` is `output = :string`). Runs in alcyon's environment:
#   test/jl.sh --project=. scripts/Combinatorics/polyhedral_omega_example.jl
# Heavy: the @benchmark sections run each computation many times (a full run took more than
# 15 minutes and 3.6 GB in 2026); run the parts you need.
using alcyon
using alcyon.Combinatorics   # PolyhedralOmega
using alcyon.Geometry: PolyhedralCone, CombinationOfCones, MacmahonLifting, EliminateCoordinates,
    EnumerateFundamentalParallelepiped, ComputeRationalFunctionStr
using alcyon.Symbolic: Value

A = Matrix{Value}(
    [
        [1 0 0 0]
        [-2 1 0 0]
        [0 -3 2 0]
        [0 0 -4 3]
    ]
);
b = Vector{Value}([0, 0, 0, 0]);

# Evaluation
using AbstractAlgebra: AbstractAlgebra, QQ, polynomial_ring
cones, fpps, r = PolyhedralOmega(A, b);
q = polynomial_ring(QQ, ["q"])[1][1]
AbstractAlgebra.evaluate(r, [q, q, q, q])

cones, fpps, r_as_str = PolyhedralOmega(A, b; output = :string);

f = Vector{Value}([10, 10, 10, 10]);
cones, fpps, r = PolyhedralOmega(A, b, f, Vector{Number}([1]); output = :string);
cones, fpps, r = PolyhedralOmega(A, b, f, Vector{Number}([1]));

println(r_as_str)

using BenchmarkTools

@benchmark (global macmahon_cone = MacmahonLifting(A, b))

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
        cone_rf_str = ComputeRationalFunctionStr(s_cone, fpps[cone])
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


@benchmark PolyhedralOmega(A, b)
@benchmark PolyhedralOmega(A, b, f, Vector{Number}([1, 2, 3, 4]))
