# alcyon.LinearAlgebra.POGASymbolic: Polyhedral Omega with Symbolics.jl output.
#
# Author: İsmail Tapan, POGA (https://github.com/ismltpn/POGA, MIT License, see LICENSE),
# branch `symbolic.jl`, src/POGA.jl (this file, moved with git mv). It is kept side by side with
# the AbstractAlgebra-based Polyhedral Omega (alcyon.LinearAlgebra.PolyhedralOmega,
# packages/LinearAlgebra/polyhedral_omega.jl). alcyon integration (Zafeirakis Zafeirakopoulos):
# module renamed from POGA to POGASymbolic.
#
# Consolidation step 1: the copies of the cone code (Cone.jl, CombinationOfCones.jl,
# EliminateCoordinates.jl, EnumerateFundamentalParallelepiped.jl, ComputeRationalFunction.jl,
# MacmahonLifting.jl) were removed; this module uses the shared PolyhedralCone and its functions
# from alcyon.Geometry (packages/Geometry/cones.jl) and MacmahonLifting from
# alcyon.LinearAlgebra. Cones with Symbolics `Num` entries are PolyhedralCone{Number} (or
# PolyhedralCone{Num}); their equality now compares contents (POGASymbolic's `.===` made equal
# cones unequal, so CombinationOfCones did not cancel). Kept here: PolyhedralOmega with
# Symbolics variables, CallableRationalFunction and the Num substitution.
module POGASymbolic

using Symbolics
import ...Geometry
using ...Geometry: Ray, PolyhedralCone, CombinationOfCones, ComputeRationalFunction,
    ComputeRationalFunctionStr, EliminateLastCoordinate, EliminateCoordinates,
    EnumerateFundamentalParallelepiped, substitute_cone
using ...LinearAlgebra: MacmahonLifting

const Cone = PolyhedralCone   # deprecated name

include("CallableRationalFunction.jl")
include("SymbolicUtils.jl")

function PolyhedralOmega(A::Matrix{T}, b::Vector{T}; rf_as_string::Bool=false) where {T<:Number}
    macmahon_cone = MacmahonLifting(A, b)
    # println("Macmahon Cone")
    # println(summary(macmahon_cone))
    list_of_cones = EliminateCoordinates(macmahon_cone, size(b, 1))

    # println("Cones")
    # println(list_of_cones)

    fpps = Dict()
    num_of_variables = length(macmahon_cone.apex)
    r_str = ""
    r = 0

    @variables x[1:num_of_variables]

    for (cone, count) in list_of_cones.cones
        fpp = EnumerateFundamentalParallelepiped(cone)
        fpps[cone] = fpp
        # println("Enumerated Parallelepiped")
        # println(fpp)
        # println("Rational Function")
        if rf_as_string
            cone_rf_str = ComputeRationalFunctionStr(cone, fpp)
            # println(cone_rf_str)
            if count != 1
                cone_rf_str = "($(count)*($(cone_rf_str)))"
            end
            if (length(r_str) > 0)
                r_str = r_str * " + " * cone_rf_str
            else
                r_str = cone_rf_str
            end
        else
            cone_rf_s = ComputeRationalFunction(cone, fpp, x) * count
            # println(cone_rf_s)
            r += cone_rf_s
        end
    end
    if rf_as_string
        return list_of_cones, fpps, r_str
    else
        return list_of_cones, fpps, CallableRationalFunction(r, x)
    end

end

function PolyhedralOmega(A::Matrix{T}, b::Vector{T}, f::Vector{T}, values::Vector{T}; rf_as_string::Bool=false) where {T<:Number}
    @variables α
    macmahon_cone = MacmahonLifting(A, b, f, α)
    # println("Macmahon Cone")
    # println(summary(macmahon_cone))
    list_of_cones = EliminateCoordinates(macmahon_cone, size(b, 1))

    # println("Cones")
    # println(list_of_cones)

    num_of_variables = length(macmahon_cone.apex)

    @variables x[1:num_of_variables]

    ret = []
    fpps = []

    for val in values
        # println("Substitute $(val) for α")
        r = 0
        r_str = ""
        inner_fpps = Dict()
        for (cone, count) in list_of_cones.cones
            s_cone = substitute_cone(cone, Dict(α => val))
            # println("Substituted cone")
            # println(summary(s_cone))
            fpp = EnumerateFundamentalParallelepiped(s_cone)
            inner_fpps[s_cone] = fpp
            # println("Enumerated Parallelepiped")
            # println(fpp)

            # println("Rational Function")
            if rf_as_string
                cone_rf_str = ComputeRationalFunctionStr(s_cone, fpp)
                # println(cone_rf_str)
                if count != 1
                    cone_rf_str = "($(count)*($(cone_rf_str)))"
                end
                if (length(r_str) > 0)
                    r_str = r_str * " + " * cone_rf_str
                else
                    r_str = cone_rf_str
                end
            else
                cone_rf_s = ComputeRationalFunction(s_cone, fpp, x) * count
                # println(cone_rf_s)
                r += cone_rf_s
            end
        end
        push!(fpps, inner_fpps)
        if rf_as_string
            push!(ret, r_str)
        else
            push!(ret, r)
        end
    end
    return list_of_cones, fpps, ret
end

export
    # Types
    Ray,
    PolyhedralCone,
    Cone,
    CombinationOfCones,
    CallableRationalFunction,
    # Functions
    ComputeRationalFunction,
    ComputeRationalFunctionStr,
    MacmahonLifting,
    EliminateLastCoordinate,
    EliminateCoordinates,
    EnumerateFundamentalParallelepiped,
    PolyhedralOmega
    # (POGASymbolic also exported PolyhedralOmegaStr, which it never defined)
end
