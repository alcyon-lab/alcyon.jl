# Polyhedral Omega: the generating function of the non-negative integer solutions of a linear
# Diophantine system A x ≥ b, by MacMahon lifting, elimination of coordinates (a signed
# combination of simplicial cones) and enumeration of fundamental parallelepipeds. Its entry
# point is `solve(::LinearSystem{ZZ,NN})`, a method of alcyon.LinearAlgebra.solve; with an
# objective, `solve(S, f, values)` is integer optimization, in alcyon.Optimization
# (src/Optimization/integer_optimization.jl).
#
# Part of alcyon.Combinatorics (included by src/Combinatorics/Combinatorics.jl). The
# algorithm computes the generating function of the lattice points of the polyhedron
# {x ≥ 0 : A x ≥ b}, the subject of alcyon.Combinatorics; its steps on cones (MacmahonLifting,
# EliminateCoordinates, EnumerateFundamentalParallelepiped, generating_function) are functions of
# alcyon.Geometry (cones.jl).
# Authors and origin:
#  - İsmail Tapan, his Polyhedral Omega implementation (https://github.com/ismltpn/POGA),
#    src/POGA.jl (its function PolyhedralOmega; this file is that one, moved with git mv). It is
#    the finished version of the Polyhedral Omega prototype of Zafeirakis Zafeirakopoulos
#    (2023-05; Expr support by İsmail Tapan 2023-10).
#  - İsmail Tapan, the Symbolics.jl version of that implementation (the repository's
#    `symbolic.jl` branch), src/POGA.jl: the same algorithm with Symbolics.jl output, merged here
#    in the concept-placement pass as `output = :symbolics` (its CallableRationalFunction is in
#    alcyon.Algebra, its Num substitution in alcyon.Geometry).
#  - Consolidation step 1 (2026): the cone code (PolyhedralCone, CombinationOfCones,
#    EliminateCoordinates, EnumerateFundamentalParallelepiped, the rational function of a cone,
#    substitute_cone) moved to alcyon.Geometry (src/Geometry/cones.jl) and the symbolic
#    scalar Value to alcyon.Symbolic; this file only keeps the algorithm (then a file of
#    alcyon.LinearAlgebra).
#  - Consolidation step 4 (2026): the generating function is computed as an
#    alcyon.Algebra.RationalGeneratingFunction (the signed sum of the generating functions of
#    the cones); the other outputs (an AbstractAlgebra fraction, a string, Symbolics.jl) are
#    conversions of it.
#  - Concept-placement pass (2026): moved with git mv from src/LinearAlgebra/ to
#    src/Combinatorics/; MacmahonLifting moved to alcyon.Geometry (cones.jl), the cone loop
#    is Geometry's `cone_generating_functions`; `solve(::LinearSystem{ZZ,NN})` moved here from
#    src/LinearAlgebra/linear_system.jl (Zafeirakis Zafeirakopoulos, consolidation step 2).
#  - 2026, the owner's decisions: `solve(S::LinearSystem{ZZ,NN}; output)` is the API (the
#    functions PolyhedralOmega and polyhedral_omega, the alias modules of the upstream package
#    names and their keywords were removed, without deprecated aliases); the algorithm is the
#    internal `_polyhedral_omega`; the variant with an objective is integer optimization,
#    alcyon.Optimization (src/Optimization/integer_optimization.jl).

using ..Geometry: MacmahonLifting, EliminateCoordinates, cone_generating_functions, _signed_sum,
    _signed_sum_string
using ..Symbolic: Value
using ..Algebra: to_fraction, CallableRationalFunction
import Symbolics             # the variables of `output = :symbolics`
import ..LinearAlgebra: solve
using ..LinearAlgebra: LinearSystem
using ..Algebra: ZZ, NN
using ..Citation: cite       # the papers implemented here, cited inside the functions

export solve

# the outputs of `solve(::LinearSystem{ZZ,NN})` (and of the objective variant of
# alcyon.Optimization)
const _SOLVE_OUTPUTS = (:generating_function, :fraction, :string, :symbolics, :cones)
function _check_output(output::Symbol)
    output in _SOLVE_OUTPUTS || throw(ArgumentError("output must be one of $(_SOLVE_OUTPUTS), not :$output"))
    return output
end

# the Symbolics.jl variables x[1:n] of `output = :symbolics`
_symbolics_variables(n::Integer) = collect(first(Symbolics.@variables x[1:n]))

# The system as inequalities `A x ≥ b` (Int matrices): an equation (`S.e[i]`) is given as two
# inequalities, A[i,:] x ≥ b[i] and -A[i,:] x ≥ -b[i] (from solve(::LinearSystem{ZZ,NN}),
# Zafeirakis Zafeirakopoulos, consolidation step 2)
function _inequalities(S::LinearSystem)
    A = Base.Matrix{Int}(S.A)
    b = Base.Vector{Int}(S.b)
    rows = Base.Vector{Int}[]
    bs = Int[]
    for i in eachindex(b)
        push!(rows, A[i, :]); push!(bs, b[i])
        if S.e[i]
            push!(rows, -A[i, :]); push!(bs, -b[i])
        end
    end
    M = isempty(rows) ? zeros(Int, 0, size(A, 2)) : permutedims(reduce(hcat, rows))
    return M, bs
end

# Polyhedral Omega for A x ≥ b, x ≥ 0 (A, b numeric; converted to `Value`s, as the elimination
# needs entries that can become rational): (cones, fpps, r) with the combination of cones
# (`EliminateCoordinates` of `MacmahonLifting(A, b)`), the fundamental parallelepipeds of its
# cones (a Dict cone => fpp; the cones made numeric, `PolyhedralCone{Number}`) and the generating
# function `r` in the form `output` (`nothing` for `:cones`). From the function PolyhedralOmega
# of İsmail Tapan's Polyhedral Omega implementation (github.com/ismltpn/POGA), src/POGA.jl, and
# of its Symbolics.jl version.
function _polyhedral_omega(A::Base.Matrix, b::Base.Vector; output::Symbol = :generating_function)
    macmahon_cone = MacmahonLifting(Base.Matrix{Value}(A), Base.Vector{Value}(b))
    list_of_cones = EliminateCoordinates(macmahon_cone, length(b))
    # the fundamental parallelepipeds and generating functions of the cones (Geometry)
    items = cone_generating_functions(list_of_cones)
    fpps = Dict{Any,Any}(it.cone => it.fpp for it in items)
    output === :cones && return list_of_cones, fpps, nothing
    output === :string && return list_of_cones, fpps, _signed_sum_string(items)
    # the signed sum of the generating functions of the cones, in the ambient space of the
    # cones after the elimination, R^n (also when no cone is left)
    n = size(A, 2)
    gf = _signed_sum(items, n)
    r = output === :generating_function ? gf :
        output === :fraction ? to_fraction(gf) :
        CallableRationalFunction(gf, _symbolics_variables(n))
    return list_of_cones, fpps, r
end

# -------------------------------------------------------------------------------------------
# solve(::LinearSystem{ZZ,NN}): a method of alcyon.LinearAlgebra.solve
# from src/LinearAlgebra/linear_system.jl (concept-placement pass, 2026), original author
# Zafeirakis Zafeirakopoulos (alcyon core, src/LinearAlgebra/LinearSystem.jl; consolidation
# step 2: it calls Polyhedral Omega); 2026: the output forms of Polyhedral Omega

"""
    solve(S::LinearSystem{ZZ,NN}; output = :generating_function)

The non-negative integer solutions of the linear Diophantine system `S` (`A x ≥ b`, row `i`
an equation `A[i,:] x = b[i]` when `S.e[i]`), `x ∈ ℕ^n`, by Polyhedral Omega
[DBLP:journals/corr/BreuerZ15](@cite) (implementation by İsmail Tapan,
[DBLP:journals/cca/AyyildizDTZ24](@cite)): their generating function
``\\sum_x x_1^{x_1} \\cdots x_n^{x_n}``, the lattice points of the polyhedron
``\\{x \\ge 0 : A x \\ge b\\}``. The MacMahon lifting of the system is a cone in
``\\mathbb{R}^{n+m}``; eliminating its last `m` coordinates gives a signed combination of
simplicial cones in ``\\mathbb{R}^n``, whose generating functions (from their fundamental
parallelepipeds) add up to the result. An equation is given to the algorithm as two
inequalities. `output` selects the form of the result:

* `:generating_function` (default): an `alcyon.Algebra.RationalGeneratingFunction` in
  `x1, …, xn`; for a bounded solution set, `count_lattice_points` of it is the number of
  solutions;
* `:fraction`: the same function as an AbstractAlgebra fraction in `x1, …, xn` over QQ
  (`alcyon.Algebra.to_fraction`);
* `:string`: the signed sum as a string (`alcyon.Algebra.expression_string` of each cone,
  `(count*(...))` for a cone counted more than once, joined by ` + `);
* `:symbolics`: an `alcyon.Algebra.CallableRationalFunction` in the Symbolics.jl variables
  `x[1:n]` (`r(2, 3)` substitutes values);
* `:cones`: the decomposition itself, a NamedTuple `(cones, fpps)`: `cones` the
  `alcyon.Geometry.CombinationOfCones` left after the elimination, `fpps` a `Dict` from each of
  its cones (made numeric, `PolyhedralCone{Number}`) to the lattice points of its fundamental
  parallelepiped.

With an objective function, `solve(S, f, values)` (`alcyon.Optimization`) gives the generating
functions that also mark the value of `f·x`.

(A method of `alcyon.LinearAlgebra.solve`, defined in alcyon.Combinatorics. Until 2026 it
returned `(cones, fpps, r)`, `r` an AbstractAlgebra fraction: that is
`solve(S; output = :cones)` and `solve(S; output = :fraction)`.)

# Examples
```julia
using alcyon
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Algebra: ZZ, NN
S = LinearSystem{ZZ,NN}([1 1], [3], [true])     # x1 + x2 = 3, x ≥ 0
gf = alcyon.Combinatorics.solve(S)              # x1^3 + x1^2 x2 + x1 x2^2 + x2^3, as a sum of cone terms
alcyon.Geometry.count_lattice_points(gf)        # 4
cones, fpps = alcyon.Combinatorics.solve(S; output = :cones)
```
"""
function solve(S::LinearSystem{ZZ,NN}; output::Symbol = :generating_function)
    cite("DBLP:journals/corr/BreuerZ15")      # the algorithm
    cite("DBLP:journals/cca/AyyildizDTZ24")   # its Julia implementation
    _check_output(output)
    A, b = _inequalities(S)
    cones, fpps, r = _polyhedral_omega(A, b; output)
    return output === :cones ? (cones = cones, fpps = fpps) : r
end
