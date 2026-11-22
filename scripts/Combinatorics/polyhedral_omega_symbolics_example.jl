# İsmail Tapan, POGA's symbolic version (https://github.com/ismltpn/POGA, branch symbolic.jl),
# example.jl.
# Review of 2026: written for the standalone POGASymbolic package (`using POGA`); now on alcyon's
# API (Polyhedral Omega with `output = :symbolics` in alcyon.Combinatorics, the cones in
# alcyon.Geometry, `Cone` is `PolyhedralCone`, `rf_as_string = true` is `output = :string`).
# Runs in alcyon's environment:
#   test/jl.sh --project=. scripts/Combinatorics/polyhedral_omega_symbolics_example.jl
using alcyon
using alcyon.Combinatorics   # PolyhedralOmega
using alcyon.Geometry: PolyhedralCone, CombinationOfCones, MacmahonLifting, EliminateCoordinates,
    EnumerateFundamentalParallelepiped, ComputeRationalFunctionStr

A = Matrix{Number}([1 1 1; 1 2 2; 1 1 2]);
b = Vector{Number}([10, 10, 10]);


cones, fpps, r = PolyhedralOmega(A, b; output = :symbolics);
cones, fpps, r = PolyhedralOmega(A, b; output = :string);

f = Vector{Number}([10, 10, 10]);
cones, fpps, r = PolyhedralOmega(A, b, f, Vector{Number}([1]); output = :string);
cones, fpps, r = PolyhedralOmega(A, b, f, Vector{Number}([1]); output = :symbolics);

using BenchmarkTools

@benchmark (global macmahon_cone = MacmahonLifting(A, b))

@benchmark (global list_of_cones = EliminateCoordinates(macmahon_cone, size(b, 1)))

function EnumerateFundamentalParallelepipedOfAll(cc::CombinationOfCones)
    fpps = Dict{PolyhedralCone,Vector{Vector{Int}}}()
    for (cone, count) in cc.cones
        fpp = EnumerateFundamentalParallelepiped(cone)
        fpps[cone] = fpp
    end
    return fpps
end
@benchmark (global fpps_of_cones = EnumerateFundamentalParallelepipedOfAll(list_of_cones))

function ComputeRationalFunctionOfAll(cc::CombinationOfCones, fpps::Dict{PolyhedralCone,Vector{Vector{Int}}})
    r_str = ""
    for (cone, count) in cc.cones
        cone_rf_str = ComputeRationalFunctionStr(cone, fpps[cone])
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


@benchmark PolyhedralOmega(A, b; output = :symbolics)
@benchmark PolyhedralOmega(A, b, f, Vector{Number}([1, 2, 3, 4]); output = :symbolics)
