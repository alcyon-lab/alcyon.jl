# Polyhedral Omega: the generating function of the non-negative integer solutions of a linear
# Diophantine system A x ≥ b, by MacMahon lifting, elimination of coordinates (a signed
# combination of simplicial cones) and enumeration of fundamental parallelepipeds.
#
# Part of alcyon.LinearAlgebra (included by packages/LinearAlgebra/LinearAlgebra.jl, after alcyon.Geometry).
# Authors and origin:
#  - İsmail Tapan, POGA (https://github.com/ismltpn/POGA, MIT License, see LICENSE.POGA),
#    src/POGA.jl (PolyhedralOmega; this file is that one, moved with git mv) and
#    src/MacmahonLifting.jl. POGA is the finished version of the Polyhedral Omega prototype of
#    Zafeirakis Zafeirakopoulos (2023-05; Expr support by İsmail Tapan 2023-10).
#  - İsmail Tapan, POGASymbolic (POGA's `symbolic.jl` branch), src/MacmahonLifting.jl: the
#    positional objective form MacmahonLifting(A, b, f, sym).
#  - Consolidation step 1 (2026): the cone code (PolyhedralCone, CombinationOfCones,
#    EliminateCoordinates, EnumerateFundamentalParallelepiped, ComputeRationalFunction,
#    substitute_cone) moved to alcyon.Geometry (packages/Geometry/cones.jl) and the symbolic
#    scalar Value to alcyon.Symbolic; this file only keeps the algorithm. It is a file of
#    alcyon.LinearAlgebra (not a module named POGA any more), so the function
#    `alcyon.LinearAlgebra.PolyhedralOmega` exists. `alcyon.LinearAlgebra.POGA` remains as a
#    deprecated alias module (end of this file).
#  - Consolidation step 4 (2026): the generating function is computed as an
#    alcyon.Algebra.RationalGeneratingFunction (the signed sum of the generating functions of
#    the cones); `polyhedral_omega` returns it, PolyhedralOmega converts it to its old outputs
#    (an AbstractAlgebra fraction, or POGA's string).
#
# NOTE: until consolidation step 2 the names Matrix, Vector, AbstractMatrix, AbstractVector were
# the module's own placeholder types inside alcyon.LinearAlgebra, hence the Base.Matrix etc. here.

using ..Geometry: PolyhedralCone, CombinationOfCones, EliminateCoordinates,
    EnumerateFundamentalParallelepiped, ComputeRationalFunction, ComputeRationalFunctionStr,
    substitute_cone, generating_function
using ..Symbolic: Value
using ..Algebra: RationalGeneratingFunction, to_fraction, poga_string
using ..Citation: cite       # the papers implemented here, cited inside the functions

export PolyhedralOmega, MacmahonLifting, polyhedral_omega

_identity_matrix(::Type{T}, n::Int) where {T} = T[i == j ? one(T) : zero(T) for i in 1:n, j in 1:n]

"""
    MacmahonLifting(A, b)

The MacMahon lifting of the system `A x ≥ b`: the cone in `R^(n+m)` with apex `(0, -b)` and
rays the columns of `[I; A]`. From POGA (İsmail Tapan), src/MacmahonLifting.jl (POGA required
`T<:Value`, POGASymbolic `T<:Number`; consolidation step 1: any entry type).
"""
function MacmahonLifting(A::Base.Matrix{T}, b::Base.Vector{T})::PolyhedralCone{T} where {T}
    cite("DBLP:journals/corr/BreuerZ15")   # Polyhedral Omega: the MacMahon lifting
    size_a = size(A)
    Id = _identity_matrix(T, size_a[2])
    new_matrix = vcat(Id, A)
    apex = append!(zeros(T, size_a[2]), -b)
    openness = zeros(Bool, size_a[2])
    rays = [Base.Vector{T}(c) for c in eachcol(new_matrix)]
    return PolyhedralCone{T}(rays, apex, openness)
end

"""
    MacmahonLifting(A, b, f, sym)
    MacmahonLifting(A, b, f; symbol = :a)

The MacMahon lifting with an objective row `f`: an extra coordinate between the variables and
the constraints, with the symbolic apex entry `sym` (a `Value` symbol, or e.g. a Symbolics.jl
variable). From POGASymbolic (positional `sym`) and POGA (keyword `symbol`; consolidation
step 1: the apex entry is `Value(symbol)` instead of POGA's `Expr(symbol)`).
"""
function MacmahonLifting(A::Base.Matrix{T}, b::Base.Vector{T}, f::Base.Vector{T}, sym)::PolyhedralCone{T} where {T}
    size_a = size(A)
    Id = _identity_matrix(T, size_a[2])
    new_matrix = vcat(Id, transpose(f), A)
    apex = append!(zeros(T, size_a[2]), T[sym], -b)
    openness = zeros(Bool, size_a[2])
    rays = [Base.Vector{T}(c) for c in eachcol(new_matrix)]
    return PolyhedralCone{T}(rays, apex, openness)
end

function MacmahonLifting(A::Base.Matrix{T}, b::Base.Vector{T}, f::Base.Vector{T}; symbol::Symbol=Symbol('a'))::PolyhedralCone{T} where {T<:Value}
    return MacmahonLifting(A, b, f, Value(symbol))
end

"""
    PolyhedralOmega(A, b; rf_as_string = false) -> (cones, fpps, r)

Polyhedral Omega for `A x ≥ b, x ≥ 0` (an equation is given as two inequalities). Returns the
combination of cones, their fundamental parallelepipeds and the rational generating function
`r` in `x1, …, x_(n+m)` (an AbstractAlgebra fraction, or a String with `rf_as_string`); the
first `n` variables mark the solution. Numeric `A, b` are converted to `Value`s.
From POGA (İsmail Tapan), src/POGA.jl. References: the Polyhedral Omega algorithm
[DBLP:journals/corr/BreuerZ15](@cite) and its Julia package POGA
[DBLP:journals/cca/AyyildizDTZ24](@cite).
"""
function PolyhedralOmega(A::Base.Matrix{T}, b::Base.Vector{T}; rf_as_string::Bool=false) where {T<:Value}
    cite("DBLP:journals/corr/BreuerZ15")   # the algorithm
    cite("DBLP:journals/cca/AyyildizDTZ24")   # its Julia package, POGA
    macmahon_cone = MacmahonLifting(A, b)
    # println("Macmahon Cone")
    # println(summary(macmahon_cone))
    list_of_cones = EliminateCoordinates(macmahon_cone, size(b, 1))

    # println("Cones")
    # println(list_of_cones)

    fpps = Dict()
    r_str = ""
    # consolidation step 4: the generating function is a RationalGeneratingFunction (in the
    # ambient space of the cones after the elimination, R^n)
    gf = RationalGeneratingFunction{Int}(size(A, 2))

    for (cone, count) in list_of_cones.cones
        cone = PolyhedralCone{Number}(cone.rays, cone.apex, cone.openness, cone.sign)
        fpp = EnumerateFundamentalParallelepiped(cone)
        fpps[cone] = fpp
        cone_gf = generating_function(cone, fpp)
        if rf_as_string
            cone_rf_str = poga_string(cone_gf)      # = ComputeRationalFunctionStr(cone, fpp)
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
        # = Σ count * ComputeRationalFunction(cone, fpp) (POGA)
        return list_of_cones, fpps, to_fraction(gf)
    end

end

"""
    PolyhedralOmega(A, b, f, values; rf_as_string = false) -> (cones, fpps, rs)

Polyhedral Omega with the objective `f`: the lifted cone gets a symbolic apex entry `α` that
is eliminated symbolically once; then for each `α` in `values` the cones are evaluated
(`substitute_cone`) and their generating function computed. From POGA (İsmail Tapan).
With `as_generating_function = true` the generating functions are
`RationalGeneratingFunction`s (consolidation step 4).
"""
function PolyhedralOmega(A::Base.Matrix{T}, b::Base.Vector{T}, f::Base.Vector{T}, values::Base.Vector{<:Number}; rf_as_string::Bool=false,
                         as_generating_function::Bool=false) where {T<:Value}
    α = Symbol("α")
    macmahon_cone = MacmahonLifting(A, b, f, symbol=α)
    # println("Macmahon Cone")
    # println(summary(macmahon_cone))
    list_of_cones = EliminateCoordinates(macmahon_cone, size(b, 1))

    # println("Cones")
    # println(list_of_cones)

    num_of_variables = length(macmahon_cone.apex)

    x = [Symbol("x_$(i)") for i in 1:num_of_variables]

    ret = []
    fpps = []

    for val in values
        # println("Substitute $(val) for α")
        gf = RationalGeneratingFunction{Int}(size(A, 2) + 1)
        r_str = ""
        inner_fpps = Dict()
        for (cone, count) in list_of_cones.cones
            s_cone = substitute_cone(cone, Dict(α => val))
            fpp = EnumerateFundamentalParallelepiped(s_cone)
            inner_fpps[s_cone] = fpp
            cone_gf = generating_function(s_cone, fpp)
            if rf_as_string
                cone_rf_str = poga_string(cone_gf)      # = ComputeRationalFunctionStr(s_cone, fpp)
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
        elseif as_generating_function
            push!(ret, gf)
        else
            push!(ret, to_fraction(gf))
        end
    end
    return list_of_cones, fpps, ret
end

"""
    polyhedral_omega(A, b) -> RationalGeneratingFunction
    polyhedral_omega(A, b, f, values) -> Vector{RationalGeneratingFunction}

Polyhedral Omega for `A x ≥ b, x ≥ 0`: the generating function `Σ_x x1^x_1 ⋯ xn^x_n` of the
non-negative integer solutions as a `RationalGeneratingFunction` in `x1, …, xn`, the signed sum
of the generating functions of the cones (the same function as the fraction of
`PolyhedralOmega`). For a bounded solution set,
`count_lattice_points(polyhedral_omega(A, b))` is the number of solutions. With an objective
`f`, one generating function for each value of the symbolic apex entry in `values`.
(consolidation step 4) References: [DBLP:journals/corr/BreuerZ15](@cite),
[DBLP:journals/cca/AyyildizDTZ24](@cite).
"""
function polyhedral_omega(A::Base.Matrix, b::Base.Vector)
    cite("DBLP:journals/corr/BreuerZ15")
    cite("DBLP:journals/cca/AyyildizDTZ24")
    cones = EliminateCoordinates(MacmahonLifting(Base.Matrix{Value}(A), Base.Vector{Value}(b)), size(b, 1))
    gf = RationalGeneratingFunction{Int}(size(A, 2))
    for (cone, count) in cones.cones
        gf += count * generating_function(cone)
    end
    return gf
end
polyhedral_omega(A::Base.Matrix, b::Base.Vector, f::Base.Vector, values::Base.Vector{<:Number}) =
    PolyhedralOmega(Base.Matrix{Value}(A), Base.Vector{Value}(b), Base.Vector{Value}(f), values;
                    as_generating_function = true)[3]

# consolidation step 1: numeric input is converted to Values (the elimination needs entries
# that can become rational)
PolyhedralOmega(A::Base.Matrix{<:Number}, b::Base.Vector{<:Number}; kw...) =
    PolyhedralOmega(Base.Matrix{Value}(A), Base.Vector{Value}(b); kw...)
PolyhedralOmega(A::Base.Matrix{<:Number}, b::Base.Vector{<:Number}, f::Base.Vector{<:Number}, values::Base.Vector{<:Number}; kw...) =
    PolyhedralOmega(Base.Matrix{Value}(A), Base.Vector{Value}(b), Base.Vector{Value}(f), values; kw...)

"""
    alcyon.LinearAlgebra.POGA

Deprecated: the former module of POGA (packages/LinearAlgebra/PolyhedralOmega). Its names now
live in alcyon.LinearAlgebra (PolyhedralOmega, MacmahonLifting), alcyon.Geometry (the cones;
`Cone` is `PolyhedralCone`) and alcyon.Symbolic (`Value`). This module only re-exports them.
"""
module POGA
    using ...Symbolic: Value
    using ...Geometry: Ray, PolyhedralCone, CombinationOfCones, ComputeRationalFunction,
        ComputeRationalFunctionStr, EliminateLastCoordinate, EliminateCoordinates,
        EnumerateFundamentalParallelepiped, substitute_cone, flip, isforward, primitive, vrep_matrix
    using ...LinearAlgebra: MacmahonLifting, PolyhedralOmega
    "Deprecated name of `alcyon.Geometry.PolyhedralCone` (POGA's `Cone`)."
    const Cone = PolyhedralCone   # deprecated name
    export
        # Types
        Value,
        Ray,
        Cone,
        CombinationOfCones,
        # Functions
        ComputeRationalFunction,
        ComputeRationalFunctionStr,
        MacmahonLifting,
        EliminateLastCoordinate,
        EliminateCoordinates,
        EnumerateFundamentalParallelepiped,
        PolyhedralOmega
end
