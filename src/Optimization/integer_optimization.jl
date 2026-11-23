# Integer optimization over the non-negative integer solutions of a linear Diophantine system,
# by Polyhedral Omega with an objective row: `solve(S::LinearSystem{ZZ,NN}, f, values)`, a
# method of alcyon.LinearAlgebra.solve.
#
# Part of alcyon.Optimization (module file src/Optimization/Optimization.jl). The algorithm is
# Polyhedral Omega (alcyon.LinearAlgebra, src/LinearAlgebra/polyhedral_omega.jl) on the MacMahon
# lifting with an objective row (alcyon.Geometry, cones.jl): the generating function of the
# solutions also marks the value of the objective function, which is what optimization needs.
# Authors and origin:
#  - İsmail Tapan, his Polyhedral Omega implementation (https://github.com/ismltpn/POGA),
#    src/POGA.jl: the method of its function PolyhedralOmega with an objective `f` and the
#    values of the symbolic apex entry, and the same method of its Symbolics.jl version (the
#    repository's `symbolic.jl` branch); merged in the concept-placement pass (2026) into
#    alcyon.Combinatorics.PolyhedralOmega(A, b, f, values) (src/Combinatorics/polyhedral_omega.jl,
#    consolidation steps 1 and 4: the cones in alcyon.Geometry, the generating functions as
#    RationalGeneratingFunctions).
#  - 2026, Zafeirakis Zafeirakopoulos: with a symbolic right-hand side,
#    `solve(S::LinearSystem{Symbolic{ZZ},NN}, f, values)` (the parametric elimination of
#    alcyon.Geometry; the shift α is one more parameter, never eliminated).
#  - 2026, the owner's decision: it is optimization, so it moved here from
#    src/Combinatorics/polyhedral_omega.jl as `solve(S, f, values; output)` on a
#    LinearSystem{ZZ,NN} (Zafeirakis Zafeirakopoulos); the MacMahon lifting with an objective row
#    stays in alcyon.Geometry (a cone operation).

"""
    solve(S::LinearSystem{ZZ,NN}, f, values; output = :generating_function)

Integer optimization of the linear objective function `f·x` over the non-negative integer
solutions `x ∈ ℕ^n` of the linear Diophantine system `S` (`A x ≥ b`, row `i` an equation when
`S.e[i]`), by Polyhedral Omega [DBLP:journals/corr/BreuerZ15](@cite) with an objective row
(implementation by İsmail Tapan, [DBLP:journals/cca/AyyildizDTZ24](@cite)).

* `f`: the coefficients of the objective function, a vector of length `n` (integers).
* `values`: values of the shift `α` of the objective (integers). The MacMahon lifting gets an
  extra coordinate between the variables and the constraints, `f·x + α`, whose apex entry is a
  symbol `α` (an `alcyon.Arithmetic.Symbolic{QQ}`): the elimination of the constraint coordinates is
  done once, symbolically, and the cones are then evaluated at `α = v` for each `v` in `values`
  (`alcyon.Geometry.substitute_cone`).

For each `v` in `values` the result is the generating function, in `n + 1` variables,

``F_v = \\sum_x x_1^{x_1} \\cdots x_n^{x_n} \\, x_{n+1}^{f \\cdot x + v}``

over the solutions `x` of `S`: its terms with ``x_{n+1}^k`` are the solutions on the level
set ``f \\cdot x = k - v``, so the extreme values of `f·x` over the solutions and the
solutions attaining them can be read from it (for `v = 0` the last exponent is the value of
`f·x` itself). Without the objective, `solve(S)` (`alcyon.LinearAlgebra`) is the generating
function of the solutions alone.

`output` selects the form of each `F_v` (a vector, in the order of `values`), as for
`solve(S)`: `:generating_function` (default, `alcyon.Algebra.RationalGeneratingFunction`s in
`x1, …, x_(n+1)`), `:fraction` (AbstractAlgebra fractions over QQ), `:string`, `:symbolics`
(Symbolics.jl expressions in the variables `x[1:n+1]`), or `:cones`: the NamedTuple
`(cones, fpps)` with `cones` the `CombinationOfCones` after the elimination (the symbol `α` in
the apexes) and `fpps` a vector with, for each value, a `Dict` from the evaluated cones to their
fundamental parallelepipeds.

(A method of `alcyon.LinearAlgebra.solve`, defined in alcyon.Optimization; until 2026 a method
of the Polyhedral Omega function of alcyon.Combinatorics on `A, b`, see the
[Removed names](@ref).)

# Examples
```julia
using alcyon
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Algebra: ZZ, NN
S = LinearSystem{ZZ,NN}([1 1], [3], [true])        # x1 + x2 = 3, x ≥ 0
F = alcyon.Optimization.solve(S, [1, 2], [0])[1]   # Σ x1^a x2^b x3^(a + 2b), (a, b) solution
alcyon.Algebra.evaluate(F, [1, 1, 2])              # Σ 2^(a + 2b) = 2^3 + 2^4 + 2^5 + 2^6
```
"""
function solve(S::LinearSystem{ZZ,NN}, f::AbstractVector{<:Number}, values::AbstractVector{<:Number};
               output::Symbol = :generating_function)
    cite("DBLP:journals/corr/BreuerZ15")      # Polyhedral Omega
    cite("DBLP:journals/cca/AyyildizDTZ24")   # its Julia implementation
    _check_output(output)
    A, b = _inequalities(S)
    length(f) == size(A, 2) ||
        throw(DimensionMismatch("objective of length $(length(f)) for $(size(A, 2)) variables"))
    cones, fpps, rs = _polyhedral_omega_objective(A, b, f, values; output)
    return output === :cones ? (cones = cones, fpps = fpps) : rs
end

# Polyhedral Omega with the objective `f`: the lifted cone gets the symbolic apex entry `α`, which
# is eliminated symbolically once; then for each value of `α` the cones are evaluated
# (`substitute_cone`) and their generating function computed (in n + 1 variables, the last one
# marking f·x + α). Returns (cones, fpps, rs): the symbolic combination of cones, for each value
# the Dict cone => fundamental parallelepiped, and the generating functions in the form `output`
# (an empty vector for `:cones`). From the function PolyhedralOmega(A, b, f, values) of İsmail
# Tapan's Polyhedral Omega implementation (github.com/ismltpn/POGA), src/POGA.jl.
function _polyhedral_omega_objective(A::Base.Matrix, b::Base.Vector, f::AbstractVector,
                                     values::AbstractVector; output::Symbol = :generating_function)
    α = Symbol("α")
    macmahon_cone = MacmahonLifting(Base.Matrix{Symbolic{Algebra.QQ}}(A), Base.Vector{Symbolic{Algebra.QQ}}(b), Base.Vector{Symbolic{Algebra.QQ}}(f);
                                    symbol = α)
    list_of_cones = EliminateCoordinates(macmahon_cone, length(b))
    n = size(A, 2) + 1
    x = output === :symbolics ? _symbolics_variables(n) : nothing
    rs = []
    fpps = []
    for val in values
        # the cones with α = val (no cancellation between them: each keeps its count)
        items = cone_generating_functions([substitute_cone(cone, Dict(α => val)) => count
                                           for (cone, count) in list_of_cones.cones])
        push!(fpps, Dict{Any,Any}(it.cone => it.fpp for it in items))
        output === :cones && continue
        if output === :string
            push!(rs, _signed_sum_string(items))
        else
            gf = _signed_sum(items, n)
            push!(rs, output === :generating_function ? gf :
                      output === :fraction ? to_fraction(gf) : to_expression(gf, x))
        end
    end
    return list_of_cones, fpps, rs
end

# -------------------------------------------------------------------------------------------
# With a symbolic right-hand side (2026, Zafeirakis Zafeirakopoulos)

"""
    solve(S::LinearSystem{Symbolic{ZZ},NN}, f, values; shift = :α, output = :generating_function)

Integer optimization of `f·x` over the non-negative integer solutions of `A x ≥ b` with a
symbolic right-hand side `b` (entries integers or symbols / expressions in parameters, see
`alcyon.Arithmetic.Symbolic`), by Polyhedral Omega [DBLP:journals/corr/BreuerZ15](@cite) with an
objective row (implementation by İsmail Tapan, [DBLP:journals/cca/AyyildizDTZ24](@cite)).

`values` is a vector of assignments (Dicts `symbol => value`), each with a value for every
parameter of `b` and, optionally, for the shift `α` of the objective (the symbol `shift`,
default `:α`; 0 when not given). For each assignment the result is the generating function, in
`n + 1` variables,

``F = \\sum_x x_1^{x_1} \\cdots x_n^{x_n} \\, x_{n+1}^{f \\cdot x + α}``

over the solutions `x` of the system with these values of the parameters: the same as
`solve(S, f, [α])` on the `LinearSystem{ZZ,NN}` with these values. The elimination is done
once: the shift `α` is a symbolic apex entry of a coordinate that is not eliminated, and the
apex entries from `b` are eliminated with guards
(`alcyon.Geometry.parametric_eliminate_coordinates`, the inconsistent branches dropped).

`output` as for `solve(S, f, values)` on a `LinearSystem{ZZ,NN}`; for `:cones` the
NamedTuple `(cones, fpps)` with `cones` the guarded `ParametricCombinationOfCones`.

# Examples
```julia
using alcyon
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Arithmetic: Symbolic
using alcyon.Algebra: ZZ, NN
S = LinearSystem{Symbolic{ZZ},NN}([1 1], [:t], [true])              # x1 + x2 = t, x ≥ 0
Fs = alcyon.Optimization.solve(S, [1, 2], [Dict(:t => 3), Dict(:t => 3, :α => 1)])
alcyon.Algebra.evaluate(Fs[1], [1, 1, 2])   # Σ 2^(a + 2b) over a + b = 3: 2^3 + 2^4 + 2^5 + 2^6
```
"""
function solve(S::LinearSystem{Symbolic{ZZ},NN}, f::AbstractVector{<:Number},
               values::AbstractVector{<:AbstractDict}; shift::Symbol = :α,
               output::Symbol = :generating_function)
    cite("DBLP:journals/corr/BreuerZ15")      # Polyhedral Omega
    cite("DBLP:journals/cca/AyyildizDTZ24")   # its Julia implementation
    _check_output(output)
    A, b = _parametric_inequalities(S)
    length(f) == size(A, 2) ||
        throw(DimensionMismatch("objective of length $(length(f)) for $(size(A, 2)) variables"))
    params = _parameters(b)
    shift in params &&
        throw(ArgumentError("the shift symbol $(shift) is a parameter of b: choose another `shift`"))
    cone = MacmahonLifting(Base.Matrix{Symbolic{Algebra.QQ}}(A), b, Base.Vector{Symbolic{Algebra.QQ}}(f), Symbolic{Algebra.QQ}(shift))
    P = parametric_eliminate_coordinates(cone, length(b))
    n = size(A, 2) + 1
    x = output === :symbolics ? _symbolics_variables(n) : nothing
    rs = []
    fpps = []
    for subs in values
        _check_assignment(params, subs)
        full = Dict{Symbol,Any}(shift => 0)
        merge!(full, subs)
        items = cone_generating_functions(substitute_combination(P, full))
        push!(fpps, Dict{Any,Any}(it.cone => it.fpp for it in items))
        output === :cones && continue
        if output === :string
            push!(rs, _signed_sum_string(items))
        else
            gf = _signed_sum(items, n)
            push!(rs, output === :generating_function ? gf :
                      output === :fraction ? to_fraction(gf) : to_expression(gf, x))
        end
    end
    return output === :cones ? (cones = P, fpps = fpps) : rs
end
