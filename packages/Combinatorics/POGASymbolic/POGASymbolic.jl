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
#
# Consolidation step 4: the generating function is computed as an
# alcyon.Algebra.RationalGeneratingFunction (the signed sum of the generating functions of the
# cones), then built in the Symbolics variables (`to_expression`, as ComputeRationalFunction(
# cone, fpp, x) did per cone); CallableRationalFunction wraps it.
"""
    alcyon.LinearAlgebra.POGASymbolic

Polyhedral Omega with Symbolics.jl output (İsmail Tapan's POGA, `symbolic.jl` branch): the
same algorithm as `alcyon.LinearAlgebra.PolyhedralOmega`, on the shared cones of
`alcyon.Geometry`, returning the generating function as a [`CallableRationalFunction`](@ref)
in Symbolics variables. Kept side by side with the AbstractAlgebra-based version.
References: [DBLP:journals/corr/BreuerZ15](@cite), [DBLP:journals/cca/AyyildizDTZ24](@cite).
"""
module POGASymbolic

using Symbolics
import ...Geometry
using ...Geometry: Ray, PolyhedralCone, CombinationOfCones, ComputeRationalFunction,
    ComputeRationalFunctionStr, EliminateLastCoordinate, EliminateCoordinates,
    EnumerateFundamentalParallelepiped, substitute_cone
using ...LinearAlgebra: MacmahonLifting
import ...Algebra
using ...Algebra: RationalGeneratingFunction, to_expression, poga_string
using ...Geometry: generating_function
using ...Citation: cite      # the papers implemented here, cited inside the functions

"Deprecated name of `alcyon.Geometry.PolyhedralCone` (POGASymbolic's `Cone`)."
const Cone = PolyhedralCone   # deprecated name

include("CallableRationalFunction.jl")
include("SymbolicUtils.jl")

"""
    POGASymbolic.PolyhedralOmega(A, b; rf_as_string = false) -> (cones, fpps, rf)
    POGASymbolic.PolyhedralOmega(A, b, f, values; rf_as_string = false) -> (cones, fpps, rfs)

Polyhedral Omega (İsmail Tapan's POGA, `symbolic.jl` branch) for the system `A x ≥ b`: the
signed combination of cones of `EliminateCoordinates`, their fundamental parallelepipeds, and
the generating function as a [`CallableRationalFunction`](@ref) in Symbolics.jl variables
`x[1:n]` (or as POGA's string with `rf_as_string`). With an objective `f` and `values`, one
generating function per value of the symbolic apex entry. Same algorithm as
`alcyon.LinearAlgebra.PolyhedralOmega`, with Symbolics.jl output.
"""
function PolyhedralOmega(A::Matrix{T}, b::Vector{T}; rf_as_string::Bool=false) where {T<:Number}
    cite("DBLP:journals/corr/BreuerZ15"); cite("DBLP:journals/cca/AyyildizDTZ24")
    macmahon_cone = MacmahonLifting(A, b)
    # println("Macmahon Cone")
    # println(summary(macmahon_cone))
    list_of_cones = EliminateCoordinates(macmahon_cone, size(b, 1))

    # println("Cones")
    # println(list_of_cones)

    fpps = Dict()
    num_of_variables = length(macmahon_cone.apex)
    r_str = ""
    gf = RationalGeneratingFunction{Int}(size(A, 2))   # consolidation step 4

    @variables x[1:num_of_variables]

    for (cone, count) in list_of_cones.cones
        fpp = EnumerateFundamentalParallelepiped(cone)
        fpps[cone] = fpp
        # println("Enumerated Parallelepiped")
        # println(fpp)
        # println("Rational Function")
        cone_gf = generating_function(cone, fpp)
        if rf_as_string
            cone_rf_str = poga_string(cone_gf)      # = ComputeRationalFunctionStr(cone, fpp)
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
            gf += count * cone_gf
        end
    end
    if rf_as_string
        return list_of_cones, fpps, r_str
    else
        return list_of_cones, fpps, CallableRationalFunction(gf, x)
    end

end

function PolyhedralOmega(A::Matrix{T}, b::Vector{T}, f::Vector{T}, values::Vector{T}; rf_as_string::Bool=false) where {T<:Number}
    cite("DBLP:journals/corr/BreuerZ15"); cite("DBLP:journals/cca/AyyildizDTZ24")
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
        gf = RationalGeneratingFunction{Int}(size(A, 2) + 1)   # consolidation step 4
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
            cone_gf = generating_function(s_cone, fpp)
            if rf_as_string
                cone_rf_str = poga_string(cone_gf)      # = ComputeRationalFunctionStr(s_cone, fpp)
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
                gf += count * cone_gf
            end
        end
        push!(fpps, inner_fpps)
        if rf_as_string
            push!(ret, r_str)
        else
            push!(ret, to_expression(gf, x))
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
