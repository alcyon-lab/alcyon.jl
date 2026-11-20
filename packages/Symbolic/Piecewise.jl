# Piecewise (case) structures of alcyon.Symbolic: constraints, conditions, index sets, cases.
#
# Authors / provenance:
#  - alcyon src/Symbolics/Piecewise.jl (Constraint, CaseCondition, CaseValue, IndexSet, Case,
#    simplify). It first appears in Sena Erdoğan's commit c74b82c (2022-02-22, "added missing
#    files and folders"); the original author is not certain from git alone (see CREDITS.md).
#  - Gizem Sungu (gizemsungu), `gizem` branch of alcyon-lab/alcyon.jl, 2021:
#    src/Structures.jl (Constraint, Condition, IndexSet, Value, Case, SymbolicMatrix) and
#    src/Init.jl (createConstraint, createCondition, createIndexSet, createValue).
#
# Consolidation step 1: the two sets of types were near-duplicates and are merged here.
#  - Constraint, IndexSet, Case: identical in both; one type each.
#  - gizem `Structures.Value` (expr, free_variables, bound_constants) is identical to
#    `CaseValue`; merged into `CaseValue` (the name `Value` is POGA's symbolic scalar, see
#    Value.jl). Conversions CaseValue <-> Value are provided.
#  - CONFLICT: gizem `Structures.Condition` held its system as `Array{Expr}`, alcyon's
#    `CaseCondition` as `Array{Constraint}`. The merged type is `CaseCondition` with a system
#    of Constraints; it can also be built from expressions (they are wrapped with
#    `createConstraint`). `Symbolic.Condition` is an alias of `CaseCondition` (not exported:
#    Base exports a different `Condition`).
#  - gizem `Structures.SymbolicMatrix` duplicated alcyon.LinearAlgebra.SymbolicMatrix (same
#    fields); it is merged into that one (src/LinearAlgebra/SymbolicMatrix.jl).

# from alcyon src/Symbolics/Piecewise.jl and gizem src/Structures.jl (identical)
mutable struct Constraint
    expr::Expr
    symbols::Array{Base.Symbol}
  end

  # from alcyon src/Symbolics/Piecewise.jl; merged with gizem src/Structures.jl `Condition`
  mutable struct CaseCondition
    system::Array{Constraint}
    symbols::Array{Base.Symbol}
  end

  # from alcyon src/Symbolics/Piecewise.jl and gizem src/Structures.jl `Value` (identical)
  mutable struct CaseValue
    expr::Expr
    free_variables::Array{Base.Symbol}
    bound_constants::Array{Base.Symbol}
  end

  # from alcyon src/Symbolics/Piecewise.jl and gizem src/Structures.jl (identical)
  mutable struct IndexSet
    conditions::Array{CaseCondition}
    dimension::Int16 # how many indices, typically 2 --> i,j
  end

  # from alcyon src/Symbolics/Piecewise.jl and gizem src/Structures.jl (identical)
  mutable struct Case
    value::CaseValue
    indices::IndexSet
  end

  # gizem's name for CaseCondition
  const Condition = CaseCondition

  # consolidation step 1: a condition from expressions (gizem's Condition held expressions)
  CaseCondition(system::AbstractVector{Expr}, symbols::AbstractVector{Symbol}) =
    CaseCondition(Constraint[createConstraint(e) for e in system], collect(Symbol, symbols))

  # the expressions of the system of a condition
  expressions(c::CaseCondition) = Expr[con.expr for con in c.system]

  # consolidation step 1: conversions between the case value and the symbolic scalar Value
  Value(v::CaseValue) = Value(v.expr, Set{Symbol}(v.free_variables), Set{Symbol}(v.bound_constants))
  CaseValue(v::Value) = CaseValue(v.val isa Expr ? v.val : Expr(:block, v.val),
                                  sort!(collect(v.free)), sort!(collect(v.bound)))

  # TODO
  function simplify(IS::IndexSet)
    return IS
  end

# ---------------------------------------------------------------------------------------------
# Constructors from gizem (Gizem Sungu), src/Init.jl (`Structures.X` -> X)

# a constraint with the symbols of its expression (operators included, see getSymbols)
function createConstraint(e::Expr)
    return Constraint(e, getSymbols(e))
end
Constraint(e::Expr) = createConstraint(e)   # consolidation step 1

# a condition from constraints; the symbols are the union of theirs, in order
function createCondition(constraints::Constraint...)
    system = Array{Constraint, 1}(undef,0)
    symbols = Array{Symbol, 1}(undef, 0)
    for constraint in constraints
        push!(system, constraint)
        for sym in constraint.symbols
            if length(findall( x -> x == sym, symbols)) == 0
                push!(symbols,sym)
            end
        end
    end
    return CaseCondition(system, symbols)
end

# an index set; its dimension is the number of distinct indices of its conditions
function createIndexSet(conditions::CaseCondition...)
    indexset_conditions = Array{CaseCondition, 1}(undef,0)
    dimensions = Array{Symbol, 1}(undef, 0)
    for condition in conditions
        push!(indexset_conditions, condition)
        for symbol in getIndices(condition.symbols)
            if length(findall( x -> x == symbol, dimensions)) == 0
                push!(dimensions, symbol)
            end
        end
    end
    return IndexSet(indexset_conditions, length(dimensions))
end

# a case value; its free variables are the indices of the expression
function createValue(expr::Expr, bounds::Array{Symbol})
    return CaseValue(expr, getIndices(expr), bounds)
end
