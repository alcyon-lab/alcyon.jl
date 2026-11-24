# Polyhedral Omega: the generating function of the non-negative integer solutions of a linear
# Diophantine system A x ≥ b, by MacMahon lifting, elimination of coordinates (a signed
# combination of simplicial cones) and enumeration of fundamental parallelepipeds. Its entry
# point is `solve(::LinearSystem{ZZ,NN})`: Polyhedral Omega solves a linear Diophantine system,
# so it is a method of alcyon.LinearAlgebra's `solve` (and so is `solve(S, values)` on a
# LinearSystem{Symbolic{ZZ},NN}, a symbolic right-hand side); with an objective,
# `solve(S, f, values)` is integer optimization, in alcyon.Optimization
# (src/Optimization/integer_optimization.jl).
#
# Part of alcyon.LinearAlgebra, its second loading stage (`_load_polyhedral_omega`, called by
# src/alcyon.jl after alcyon.Geometry, whose cones it needs). The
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
#    scalar Value to alcyon.Symbolic (since 2026 Symbolic{D} of alcyon.Arithmetic); this file only keeps the algorithm (then a file of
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
#  - 2026, Zafeirakis Zafeirakopoulos: a symbolic right-hand side, `solve(S, values)` on a
#    LinearSystem{Symbolic{ZZ},NN} (the parametric elimination of alcyon.Geometry, cones.jl).
#  - 2026, the owner's decision: Polyhedral Omega solves a linear (Diophantine) system, so it
#    moved back to alcyon.LinearAlgebra (git mv from src/Combinatorics/polyhedral_omega.jl).

using ..Geometry: MacmahonLifting, EliminateCoordinates, cone_generating_functions, _signed_sum,
    _signed_sum_string, parametric_eliminate_coordinates, substitute_combination
# the entries of the cones are Symbolic{Algebra.QQ}, the symbolic values of alcyon.Arithmetic
# (alcyon.Symbolic's Value until 2026), since the elimination divides
using ..Algebra: to_fraction, CallableRationalFunction
import Symbolics             # the variables of `output = :symbolics`
using ..Algebra: NN          # (ZZ is alcyon's, linear_system.jl)
using ..Citation: cite       # the papers implemented here, cited inside the functions

export solve
# the deprecated path alcyon.LinearAlgebra.MacmahonLifting (MacmahonLifting moved to
# alcyon.Geometry in the concept-placement pass; until 2026 a binding made by src/alcyon.jl)
export MacmahonLifting

# the outputs of `solve(::LinearSystem{ZZ,NN})` (and of the objective variant of
# alcyon.Optimization)
const _SOLVE_OUTPUTS = (:generating_function, :fraction, :string, :symbolics, :cones)
function _check_output(output::Symbol)
    output in _SOLVE_OUTPUTS || throw(ArgumentError("output must be one of $(_SOLVE_OUTPUTS), not :$output"))
    return output
end

# the Symbolics.jl variables x[1:n] of `output = :symbolics`
_symbolics_variables(n::Integer) = collect(first(Symbolics.@variables x[1:n]))

# The system as inequalities `A x ≥ b` (`A` an Int matrix, `b` Ints or `Symbolic{QQ}`s): an equation (`S.e[i]`) is given as two
# inequalities, A[i,:] x ≥ b[i] and -A[i,:] x ≥ -b[i] (from solve(::LinearSystem{ZZ,NN}),
# Zafeirakis Zafeirakopoulos, consolidation step 2)
_inequalities(S::LinearSystem) = _inequalities(Base.Matrix{Int}(S.A), Base.Vector{Int}(S.b), S.e)
function _inequalities(A::Base.Matrix{Int}, b::Base.Vector{T}, e) where {T}
    rows = Base.Vector{Int}[]
    bs = T[]
    for i in eachindex(b)
        push!(rows, A[i, :]); push!(bs, b[i])
        if e[i]
            push!(rows, -A[i, :]); push!(bs, -b[i])
        end
    end
    M = isempty(rows) ? zeros(Int, 0, size(A, 2)) : permutedims(reduce(hcat, rows))
    return M, bs
end

# Polyhedral Omega for A x ≥ b, x ≥ 0 (A, b numeric; converted to `Symbolic{QQ}`s, as the elimination
# needs entries that can become rational): (cones, fpps, r) with the combination of cones
# (`EliminateCoordinates` of `MacmahonLifting(A, b)`), the fundamental parallelepipeds of its
# cones (a Dict cone => fpp; the cones made numeric, `PolyhedralCone{Number}`) and the generating
# function `r` in the form `output` (`nothing` for `:cones`). From the function PolyhedralOmega
# of İsmail Tapan's Polyhedral Omega implementation (github.com/ismltpn/POGA), src/POGA.jl, and
# of its Symbolics.jl version.
function _polyhedral_omega(A::Base.Matrix, b::Base.Vector; output::Symbol = :generating_function)
    macmahon_cone = MacmahonLifting(Base.Matrix{Symbolic{Algebra.QQ}}(A), Base.Vector{Symbolic{Algebra.QQ}}(b))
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

# -------------------------------------------------------------------------------------------
# solve(::LinearSystem{Symbolic{ZZ},NN}, values): a symbolic right-hand side (2026, Zafeirakis
# Zafeirakopoulos)

# the entries of A: integers (the rays of the cones must be numeric)
_integer_entry(x::Integer) = Int(x)
_integer_entry(x::Number) = isinteger(x) ? Int(x) :
    throw(ArgumentError("LinearSystem{Symbolic{ZZ},NN}: the entry $(x) is not an integer"))
_integer_entry(x::Symbolic) = _integer_entry(x.val)
_integer_entry(x::Union{Symbol,Expr}) =
    throw(ArgumentError("LinearSystem{Symbolic{ZZ},NN}: the symbolic entry $(x) of A; symbols are allowed only in b (Polyhedral Omega needs numeric rays)"))
_integer_entry(x::Symbolics.Num) = _no_num(x)
_integer_entry(x) = throw(ArgumentError("LinearSystem{Symbolic{ZZ},NN}: unsupported entry $(x) of A"))

# the entries of b: integers or symbols / expressions in the parameters, as `Symbolic{QQ}`s
_rhs_entry(x::Union{Symbol,Expr}) = Symbolic{Algebra.QQ}(x)
_rhs_entry(x::Symbolic) = x.val isa Number ? Symbolic{Algebra.QQ}(_integer_entry(x.val)) : Symbolic{Algebra.QQ}(x)
_rhs_entry(x::Number) = Symbolic{Algebra.QQ}(_integer_entry(x))
_rhs_entry(x::Symbolics.Num) = _no_num(x)
_rhs_entry(x) = throw(ArgumentError("LinearSystem{Symbolic{ZZ},NN}: unsupported entry $(x) of b"))

_no_num(x) = throw(ArgumentError("LinearSystem{Symbolic{ZZ},NN}: Symbolics.jl entries ($(x)) are not supported; write the parameters as Symbols or Exprs, e.g. :t or :(2s - 1)"))

"""
    solve(S::LinearSystem{Symbolic{ZZ},NN}, values; output = :generating_function)

Polyhedral Omega [DBLP:journals/corr/BreuerZ15](@cite) with a symbolic right-hand side: the
non-negative integer solutions `x ∈ ℕ^n` of `A x ≥ b` (row `i` an equation when `S.e[i]`),
where `A` is an integer matrix and the entries of `b` are integers or symbols / expressions in
parameters (`Symbol`, `Expr` or a `Symbolic` value of alcyon.Arithmetic, e.g. `[:t, :(2s - 1)]`), for each
assignment of the parameters in `values` (a vector of Dicts `symbol => value`).

The elimination is done once, symbolically (`alcyon.Geometry.parametric_eliminate_coordinates`):
an elimination step depends on the sign of an apex entry, which is now an expression in the
parameters, so both branches are kept, guarded by the conditions `entry ≥ 0` and `entry < 0`;
the conditions are checked for consistency (`alcyon.Geometry.consistent_guards`: Fourier–Motzkin), and a branch
that no values reach is dropped.
For each assignment the cones whose guards hold are evaluated
(`alcyon.Geometry.substitute_combination`); they are the cones that `solve` gives on the
`LinearSystem{ZZ,NN}` with these values, so the result is the same generating function.

The result is a vector with, for each assignment, the generating function
``\\sum_x x_1^{x_1} \\cdots x_n^{x_n}`` of the solutions in the form `output`, as for
`solve(::LinearSystem{ZZ,NN})`: `:generating_function` (default), `:fraction`, `:string`,
`:symbolics`; or, for `:cones`, the NamedTuple `(cones, fpps)` with `cones` the guarded
`alcyon.Geometry.ParametricCombinationOfCones` and `fpps` a vector with, for each assignment, a
`Dict` from its evaluated cones to their fundamental parallelepipeds.

Symbols are allowed only in `b` (the rays of the cones come from `A` and must be numeric);
Symbolics.jl `Num` entries are not supported. (2026, Zafeirakis Zafeirakopoulos; the cone
algorithms are İsmail Tapan's implementation, [DBLP:journals/cca/AyyildizDTZ24](@cite).)

# Examples
```julia
using alcyon
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Arithmetic: Symbolic
using alcyon.Algebra: ZZ, NN
S = LinearSystem{Symbolic{ZZ},NN}([1 1], [:t], [true])          # x1 + x2 = t, x ≥ 0
gfs = alcyon.Combinatorics.solve(S, [Dict(:t => t) for t in -1:3])
alcyon.Geometry.count_lattice_points.(gfs)                    # [0, 1, 2, 3, 4]
```
"""
function solve(S::LinearSystem{Symbolic{ZZ},NN}, values::AbstractVector{<:AbstractDict};
               output::Symbol = :generating_function)
    cite("DBLP:journals/corr/BreuerZ15")      # the algorithm
    cite("DBLP:journals/cca/AyyildizDTZ24")   # its Julia implementation
    _check_output(output)
    M, bs = _parametric_inequalities(S)
    cones, fpps, rs = _parametric_polyhedral_omega(M, bs, values; output)
    return output === :cones ? (cones = cones, fpps = fpps) : rs
end

# the inequalities `A x ≥ b` of a LinearSystem{Symbolic{ZZ}} (`A` an Int matrix, `b` Symbolic{QQ}),
# the entries checked (also used by alcyon.Optimization)
function _parametric_inequalities(S::LinearSystem)
    A = Base.Matrix{Int}(map(_integer_entry, S.A))
    b = Base.Vector{Symbolic{Algebra.QQ}}(map(_rhs_entry, S.b))
    return _inequalities(A, b, S.e)
end

# the parameters (free symbols) of `b`
_parameters(b) = reduce(union, (v.free for v in b); init = Set{Symbol}())

# an assignment must give a value to every parameter
function _check_assignment(params, subs)
    missing_params = setdiff(params, keys(subs))
    isempty(missing_params) ||
        throw(ArgumentError("no value for the parameters $(sort!(collect(missing_params)))"))
    return subs
end

# Polyhedral Omega with symbols in `b`: the guarded elimination once, then for each assignment
# the cones whose guards hold, evaluated, and their generating function (as in
# _polyhedral_omega). Returns (P, fpps, rs): the ParametricCombinationOfCones, for each
# assignment the Dict cone => fundamental parallelepiped, and the results in the form `output`
# (an empty vector for `:cones`).
function _parametric_polyhedral_omega(A::Base.Matrix{Int}, b::Base.Vector{Symbolic{Algebra.QQ}}, values;
                                      output::Symbol = :generating_function)
    P = parametric_eliminate_coordinates(MacmahonLifting(Base.Matrix{Symbolic{Algebra.QQ}}(A), b), length(b))
    params = _parameters(b)
    n = size(A, 2)
    x = output === :symbolics ? _symbolics_variables(n) : nothing
    rs = []
    fpps = []
    for subs in values
        _check_assignment(params, subs)
        items = cone_generating_functions(substitute_combination(P, subs))
        push!(fpps, Dict{Any,Any}(it.cone => it.fpp for it in items))
        output === :cones && continue
        if output === :string
            push!(rs, _signed_sum_string(items))
        else
            gf = _signed_sum(items, n)
            push!(rs, output === :generating_function ? gf :
                      output === :fraction ? to_fraction(gf) : CallableRationalFunction(gf, x))
        end
    end
    return P, fpps, rs
end
