# Polyhedral Omega: the generating function of the non-negative integer solutions of a linear
# Diophantine system A x ≥ b, by MacMahon lifting, elimination of coordinates (a signed
# combination of simplicial cones) and enumeration of fundamental parallelepipeds.
#
# Part of alcyon.Combinatorics (included by src/Combinatorics/Combinatorics.jl). The
# algorithm computes the generating function of the lattice points of the polyhedron
# {x ≥ 0 : A x ≥ b}, the subject of alcyon.Combinatorics; its steps on cones (MacmahonLifting,
# EliminateCoordinates, EnumerateFundamentalParallelepiped, generating_function) are functions of
# alcyon.Geometry (cones.jl).
# Authors and origin:
#  - İsmail Tapan, POGA (https://github.com/ismltpn/POGA),
#    src/POGA.jl (PolyhedralOmega; this file is that one, moved with git mv). POGA is the
#    finished version of the Polyhedral Omega prototype of Zafeirakis Zafeirakopoulos (2023-05;
#    Expr support by İsmail Tapan 2023-10).
#  - İsmail Tapan, POGASymbolic (POGA's `symbolic.jl` branch), src/POGA.jl (in alcyon:
#    packages/LinearAlgebra/POGASymbolic/POGASymbolic.jl): the same algorithm with Symbolics.jl
#    output, merged here in the concept-placement pass as `output = :symbolics` (its
#    CallableRationalFunction is in alcyon.Algebra, its Num substitution in alcyon.Geometry;
#    alcyon.LinearAlgebra.POGASymbolic is a deprecated alias module, compat.jl).
#  - Consolidation step 1 (2026): the cone code (PolyhedralCone, CombinationOfCones,
#    EliminateCoordinates, EnumerateFundamentalParallelepiped, ComputeRationalFunction,
#    substitute_cone) moved to alcyon.Geometry (src/Geometry/cones.jl) and the symbolic
#    scalar Value to alcyon.Symbolic; this file only keeps the algorithm. It was a file of
#    alcyon.LinearAlgebra (not a module named POGA any more), so the function
#    `alcyon.LinearAlgebra.PolyhedralOmega` existed.
#  - Consolidation step 4 (2026): the generating function is computed as an
#    alcyon.Algebra.RationalGeneratingFunction (the signed sum of the generating functions of
#    the cones); `polyhedral_omega` returns it, PolyhedralOmega converts it to its old outputs
#    (an AbstractAlgebra fraction, or POGA's string).
#  - Concept-placement pass (2026): moved with git mv from src/LinearAlgebra/ to
#    src/Combinatorics/; MacmahonLifting moved to alcyon.Geometry (cones.jl), the cone loop
#    is Geometry's `cone_generating_functions`; `solve(::LinearSystem{ZZ,NN})` moved here from
#    src/LinearAlgebra/linear_system.jl (Zafeirakis Zafeirakopoulos, consolidation step 2).
#    The deprecated alias modules POGA and POGASymbolic are in compat.jl; src/alcyon.jl binds
#    the old paths alcyon.LinearAlgebra.{PolyhedralOmega, polyhedral_omega, MacmahonLifting,
#    POGA, POGASymbolic}.

using ..Geometry: PolyhedralCone, CombinationOfCones, MacmahonLifting, EliminateCoordinates,
    substitute_cone, cone_generating_functions, _signed_sum, _signed_sum_string
using ..Symbolic: Value
using ..Algebra: RationalGeneratingFunction, to_fraction, to_expression, CallableRationalFunction
import Symbolics             # the variables of `output = :symbolics` (POGASymbolic)
import ..LinearAlgebra: solve
using ..LinearAlgebra: LinearSystem
using ..Algebra: ZZ, NN
using ..Citation: cite       # the papers implemented here, cited inside the functions

export PolyhedralOmega, polyhedral_omega

# the output form of PolyhedralOmega (concept-placement pass: one keyword `output` for the
# outputs of POGA (fraction, string), of consolidation step 4 (generating function) and of
# POGASymbolic (Symbolics.jl); `rf_as_string` and `as_generating_function` are POGA's keywords,
# kept)
const _PO_OUTPUTS = (:fraction, :string, :generating_function, :symbolics)
function _po_output(output::Symbol, rf_as_string::Bool, as_generating_function::Bool)
    rf_as_string && return :string
    as_generating_function && return :generating_function
    output in _PO_OUTPUTS || throw(ArgumentError("output must be one of $(_PO_OUTPUTS), not :$output"))
    return output
end

# the Symbolics.jl variables x[1:n] of POGASymbolic's outputs
_symbolics_variables(n::Integer) = collect(first(Symbolics.@variables x[1:n]))

"""
    PolyhedralOmega(A, b; output = :fraction) -> (cones, fpps, r)

Polyhedral Omega for `A x ≥ b, x ≥ 0` (an equation is given as two inequalities). Returns the
combination of cones (`EliminateCoordinates` of `MacmahonLifting(A, b)`), their fundamental
parallelepipeds and the rational generating function `r` in `x1, …, x_(n+m)` of the solutions;
the first `n` variables mark the solution. Numeric `A, b` are converted to `Value`s. `output`:
* `:fraction`: an AbstractAlgebra fraction over QQ (POGA);
* `:string`: POGA's string (also `rf_as_string = true`, POGA's keyword), equivalent to POGA's:
  the exponents of the rays are printed as integers (`x1^(1)`, POGA: `x1^(1//1)`);
* `:generating_function`: the exact `alcyon.Algebra.RationalGeneratingFunction` (as
  [`polyhedral_omega`](@ref));
* `:symbolics`: an `alcyon.Algebra.CallableRationalFunction` in Symbolics.jl variables
  `x[1:n+m]` (POGASymbolic's output, a conversion of the generating function).
From POGA (İsmail Tapan), src/POGA.jl, and POGASymbolic (merged in the concept-placement pass).
References: the Polyhedral Omega algorithm [DBLP:journals/corr/BreuerZ15](@cite) and its Julia
package POGA [DBLP:journals/cca/AyyildizDTZ24](@cite).
"""
function PolyhedralOmega(A::Base.Matrix{T}, b::Base.Vector{T}; output::Symbol = :fraction,
                         rf_as_string::Bool = false, as_generating_function::Bool = false) where {T<:Value}
    cite("DBLP:journals/corr/BreuerZ15")   # the algorithm
    cite("DBLP:journals/cca/AyyildizDTZ24")   # its Julia package, POGA
    output = _po_output(output, rf_as_string, as_generating_function)
    macmahon_cone = MacmahonLifting(A, b)
    list_of_cones = EliminateCoordinates(macmahon_cone, size(b, 1))
    # the fundamental parallelepipeds and generating functions of the cones (Geometry); the
    # cones are made numeric (PolyhedralCone{Number}) and the fpps keyed by them, as in POGA
    items = cone_generating_functions(list_of_cones)
    fpps = Dict{Any,Any}(it.cone => it.fpp for it in items)
    output === :string && return list_of_cones, fpps, _signed_sum_string(items)
    # = Σ count * ComputeRationalFunction(cone, fpp) (POGA); consolidation step 4: a
    # RationalGeneratingFunction in the ambient space of the cones after the elimination, R^n
    gf = _signed_sum(items, size(A, 2))
    r = output === :fraction ? to_fraction(gf) :
        output === :generating_function ? gf :
        CallableRationalFunction(gf, _symbolics_variables(length(macmahon_cone.apex)))   # POGASymbolic
    return list_of_cones, fpps, r
end

"""
    PolyhedralOmega(A, b, f, values; output = :fraction) -> (cones, fpps, rs)

Polyhedral Omega with the objective `f`: the lifted cone gets a symbolic apex entry `α` that
is eliminated symbolically once; then for each `α` in `values` the cones are evaluated
(`substitute_cone`) and their generating function computed (in `n + 1` variables, the last
one marking `f·x + α`). `output` as for `PolyhedralOmega(A, b)`, except that `:symbolics`
gives POGASymbolic's Symbolics.jl expressions (`to_expression` in `x[1:n+1+m]`); POGA's
keywords `rf_as_string` and `as_generating_function` (consolidation step 4) are kept. From
POGA (İsmail Tapan) and POGASymbolic (merged in the concept-placement pass).
"""
function PolyhedralOmega(A::Base.Matrix{T}, b::Base.Vector{T}, f::Base.Vector{T}, values::Base.Vector{<:Number};
                         output::Symbol = :fraction, rf_as_string::Bool = false,
                         as_generating_function::Bool = false) where {T<:Value}
    cite("DBLP:journals/corr/BreuerZ15"); cite("DBLP:journals/cca/AyyildizDTZ24")
    output = _po_output(output, rf_as_string, as_generating_function)
    α = Symbol("α")
    macmahon_cone = MacmahonLifting(A, b, f, symbol=α)
    list_of_cones = EliminateCoordinates(macmahon_cone, size(b, 1))
    x = output === :symbolics ? _symbolics_variables(length(macmahon_cone.apex)) : nothing
    ret = []
    fpps = []
    for val in values
        # the cones with α = val (no cancellation between them: each keeps its count)
        items = cone_generating_functions([substitute_cone(cone, Dict(α => val)) => count
                                           for (cone, count) in list_of_cones.cones])
        push!(fpps, Dict{Any,Any}(it.cone => it.fpp for it in items))
        if output === :string
            push!(ret, _signed_sum_string(items))
        else
            gf = _signed_sum(items, size(A, 2) + 1)
            push!(ret, output === :fraction ? to_fraction(gf) :
                       output === :generating_function ? gf : to_expression(gf, x))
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
                    output = :generating_function)[3]

# consolidation step 1: numeric input is converted to Values (the elimination needs entries
# that can become rational)
PolyhedralOmega(A::Base.Matrix{<:Number}, b::Base.Vector{<:Number}; kw...) =
    PolyhedralOmega(Base.Matrix{Value}(A), Base.Vector{Value}(b); kw...)
PolyhedralOmega(A::Base.Matrix{<:Number}, b::Base.Vector{<:Number}, f::Base.Vector{<:Number}, values::Base.Vector{<:Number}; kw...) =
    PolyhedralOmega(Base.Matrix{Value}(A), Base.Vector{Value}(b), Base.Vector{Value}(f), values; kw...)

# -------------------------------------------------------------------------------------------
# solve(::LinearSystem{ZZ,NN}): a method of alcyon.LinearAlgebra.solve
# from src/LinearAlgebra/linear_system.jl (concept-placement pass, 2026), original author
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
