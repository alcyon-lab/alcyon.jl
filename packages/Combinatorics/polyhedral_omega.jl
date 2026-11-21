# Polyhedral Omega: the generating function of the non-negative integer solutions of a linear
# Diophantine system A x ≥ b, by MacMahon lifting, elimination of coordinates (a signed
# combination of simplicial cones) and enumeration of fundamental parallelepipeds.
#
# Part of alcyon.Combinatorics (included by packages/Combinatorics/Combinatorics.jl). The
# algorithm computes the generating function of the lattice points of the polyhedron
# {x ≥ 0 : A x ≥ b}, the subject of alcyon.Combinatorics; its steps on cones (MacmahonLifting,
# EliminateCoordinates, EnumerateFundamentalParallelepiped, generating_function) are functions of
# alcyon.Geometry (cones.jl).
# Authors and origin:
#  - İsmail Tapan, POGA (https://github.com/ismltpn/POGA, MIT License, see LICENSE.POGA),
#    src/POGA.jl (PolyhedralOmega; this file is that one, moved with git mv). POGA is the
#    finished version of the Polyhedral Omega prototype of Zafeirakis Zafeirakopoulos (2023-05;
#    Expr support by İsmail Tapan 2023-10).
#  - İsmail Tapan, POGASymbolic (POGA's `symbolic.jl` branch), src/POGA.jl: the same algorithm
#    with Symbolics.jl output (`output = :symbolics`).
#  - Consolidation step 1 (2026): the cone code (PolyhedralCone, CombinationOfCones,
#    EliminateCoordinates, EnumerateFundamentalParallelepiped, ComputeRationalFunction,
#    substitute_cone) moved to alcyon.Geometry (packages/Geometry/cones.jl) and the symbolic
#    scalar Value to alcyon.Symbolic; this file only keeps the algorithm. It was a file of
#    alcyon.LinearAlgebra (not a module named POGA any more), so the function
#    `alcyon.LinearAlgebra.PolyhedralOmega` existed.
#  - Consolidation step 4 (2026): the generating function is computed as an
#    alcyon.Algebra.RationalGeneratingFunction (the signed sum of the generating functions of
#    the cones); `polyhedral_omega` returns it, PolyhedralOmega converts it to its old outputs
#    (an AbstractAlgebra fraction, or POGA's string).
#  - Concept-placement pass (2026): moved with git mv from packages/LinearAlgebra/ to
#    packages/Combinatorics/; MacmahonLifting moved to alcyon.Geometry (cones.jl), the cone loop
#    is Geometry's `cone_generating_functions`; `solve(::LinearSystem{ZZ,NN})` moved here from
#    packages/LinearAlgebra/linear_system.jl (Zafeirakis Zafeirakopoulos, consolidation step 2).
#    The deprecated alias modules POGA and POGASymbolic are in compat.jl; src/alcyon.jl binds
#    the old paths alcyon.LinearAlgebra.{PolyhedralOmega, polyhedral_omega, MacmahonLifting,
#    POGA, POGASymbolic}.

using ..Geometry: PolyhedralCone, CombinationOfCones, MacmahonLifting, EliminateCoordinates,
    substitute_cone, cone_generating_functions, _signed_sum, _signed_sum_string
using ..Symbolic: Value
using ..Algebra: RationalGeneratingFunction, to_fraction
import ..LinearAlgebra: solve
using ..LinearAlgebra: LinearSystem
using ..Algebra: ZZ, NN
using ..Citation: cite       # the papers implemented here, cited inside the functions

export PolyhedralOmega, polyhedral_omega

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
    list_of_cones = EliminateCoordinates(macmahon_cone, size(b, 1))
    # the fundamental parallelepipeds and generating functions of the cones (Geometry); the
    # cones are made numeric (PolyhedralCone{Number}) and the fpps keyed by them, as in POGA
    items = cone_generating_functions(list_of_cones)
    fpps = Dict{Any,Any}(it.cone => it.fpp for it in items)
    rf_as_string && return list_of_cones, fpps, _signed_sum_string(items)
    # = Σ count * ComputeRationalFunction(cone, fpp) (POGA); consolidation step 4: a
    # RationalGeneratingFunction in the ambient space of the cones after the elimination, R^n
    return list_of_cones, fpps, to_fraction(_signed_sum(items, size(A, 2)))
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
    list_of_cones = EliminateCoordinates(macmahon_cone, size(b, 1))
    ret = []
    fpps = []
    for val in values
        # the cones with α = val (no cancellation between them: each keeps its count)
        items = cone_generating_functions([substitute_cone(cone, Dict(α => val)) => count
                                           for (cone, count) in list_of_cones.cones])
        push!(fpps, Dict{Any,Any}(it.cone => it.fpp for it in items))
        if rf_as_string
            push!(ret, _signed_sum_string(items))
        else
            gf = _signed_sum(items, size(A, 2) + 1)
            push!(ret, as_generating_function ? gf : to_fraction(gf))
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
    # = generating_function(cones) (Geometry), in size(A, 2) variables also when no cone is left
    return _signed_sum(cone_generating_functions(cones), size(A, 2))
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

# -------------------------------------------------------------------------------------------
# solve(::LinearSystem{ZZ,NN}): a method of alcyon.LinearAlgebra.solve
# from packages/LinearAlgebra/linear_system.jl (concept-placement pass, 2026), original author
# Zafeirakis Zafeirakopoulos (alcyon core, src/LinearAlgebra/LinearSystem.jl; consolidation
# step 2: it calls Polyhedral Omega)

"""
    solve(S::LinearSystem{ZZ,NN}) -> (cones, fpps, r)

The non-negative integer solutions of the linear Diophantine system `S`, by Polyhedral Omega
(see [`PolyhedralOmega`](@ref)): `r` is their generating function, a rational function in
`x1, …, x_(n+m)` whose first `n` variables mark the solution. Equations (`e[i]` true) are
given to Polyhedral Omega as two inequalities. (A method of `alcyon.LinearAlgebra.solve`,
defined in alcyon.Combinatorics.)
"""
function solve(S::LinearSystem{ZZ,NN})
    rows = Base.Vector{Int}[]
    A = Base.Matrix{Int}(S.A)
    b = Base.Vector{Int}(S.b)
    Arows = [A[i, :] for i in axes(A, 1)]
    bs = Int[]
    for i in eachindex(b)
        push!(rows, Arows[i]); push!(bs, b[i])
        if S.e[i]
            push!(rows, -Arows[i]); push!(bs, -b[i])
        end
    end
    M = isempty(rows) ? zeros(Int, 0, size(A, 2)) : permutedims(reduce(hcat, rows))
    return PolyhedralOmega(M, bs)
end
