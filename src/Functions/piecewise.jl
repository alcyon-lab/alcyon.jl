# Piecewise (case) structures of alcyon.Functions: constraints, conditions, index sets, cases
# (the entries of alcyon.LinearAlgebra.SymbolicMatrix). In alcyon.Symbolic until 2026
# (src/Symbolic/piecewise.jl), when that module was dissolved, briefly in alcyon.LinearAlgebra
# (src/LinearAlgebra/piecewise.jl), then in the new module alcyon.Functions (git mv).
#
# Authors / provenance:
#  - alcyon src/Symbolics/Piecewise.jl (Constraint, CaseCondition, CaseValue, IndexSet, Case,
#    simplify). It first appears in Sena Erdoğan's commit c74b82c (2022-02-22, "added missing
#    files and folders"); the original author is not certain from git alone (see CREDITS.md).
#  - Gizem Sungu (gizemsungu), `gizem` branch of alcyon-lab/alcyon.jl, 2021:
#    src/Structures.jl (Constraint, Condition, IndexSet, Value, Case, SymbolicMatrix) and
#    src/Init.jl (createConstraint, createCondition, createIndexSet, createValue, now
#    createCaseValue) and
#    src/Util.jl (putUniqElement; in packages/Symbolic/Util.jl until the concept-placement pass).
#
# Consolidation step 1: the two sets of types were near-duplicates and are merged here.
#  - Constraint, IndexSet, Case: identical in both; one type each.
#  - gizem `Structures.Value` (expr, free_variables, bound_constants) is identical to
#    `CaseValue`; merged into `CaseValue` (the name `Value` was the symbolic scalar of
#    Polyhedral Omega, since 2026 `alcyon.Arithmetic.Symbolic{D}`). Conversions
#    CaseValue <-> Symbolic{D} are provided.
#  - CONFLICT: gizem `Structures.Condition` held its system as `Array{Expr}`, alcyon's
#    `CaseCondition` as `Array{Constraint}`. The merged type is `CaseCondition` with a system
#    of Constraints; it can also be built from expressions (they are wrapped with
#    `createConstraint`). `Condition` is an alias of `CaseCondition` (not exported:
#    Base exports a different `Condition`).
#  - gizem `Structures.SymbolicMatrix` duplicated alcyon.LinearAlgebra.SymbolicMatrix (same
#    fields); it is merged into that one (src/LinearAlgebra/symbolic_matrix.jl).

export Constraint, CaseCondition, CaseValue, IndexSet, Case

# from alcyon src/Symbolics/Piecewise.jl and gizem src/Structures.jl (identical)
"""
    Constraint(expr::Expr)

A constraint of a piecewise definition: an expression (e.g. `:(i <= j)`) and the symbols it
contains (`createConstraint`).
"""
mutable struct Constraint
    expr::Expr
    symbols::Array{Base.Symbol}
  end

  # from alcyon src/Symbolics/Piecewise.jl; merged with gizem src/Structures.jl `Condition`
  """
      CaseCondition(system::Vector{Constraint}, symbols)
      CaseCondition(system::Vector{Expr}, symbols)

  The condition of a case: a system of `Constraint`s and their symbols (`createCondition`).
  `Symbolic.Condition` is an alias (Gizem Sungu's name).
  """
  mutable struct CaseCondition
    system::Array{Constraint}
    symbols::Array{Base.Symbol}
  end

  # from alcyon src/Symbolics/Piecewise.jl and gizem src/Structures.jl `Value` (identical)
  """
      CaseValue(expr::Expr, free_variables, bound_constants)

  The value of a case: an expression with its free variables (the indices) and bound
  constants (`createCaseValue`). Converts to and from the symbolic values
  `alcyon.Arithmetic.Symbolic{D}`.
  """
  mutable struct CaseValue
    expr::Expr
    free_variables::Array{Base.Symbol}
    bound_constants::Array{Base.Symbol}
  end

  # from alcyon src/Symbolics/Piecewise.jl and gizem src/Structures.jl (identical)
  """
      IndexSet(conditions::Vector{CaseCondition}, dimension)

  An index set: the conditions that its indices satisfy and the number of indices
  (`dimension`, typically 2 for `i, j`); built with `createIndexSet`.
  """
  mutable struct IndexSet
    conditions::Array{CaseCondition}
    dimension::Int16 # how many indices, typically 2 --> i,j
  end

  # from alcyon src/Symbolics/Piecewise.jl and gizem src/Structures.jl (identical)
  """
      Case(value::CaseValue, indices::IndexSet)

  One case of a piecewise definition: a value on an index set.
  """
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

  # consolidation step 1: conversions between the case value and the symbolic scalar Value (since
  # 2026 the symbolic values Symbolic{D} of alcyon.Arithmetic)
  Arithmetic.Symbolic{D}(v::CaseValue) where {D} =
    Symbolic{D}(v.expr, Set{Symbol}(v.free_variables), Set{Symbol}(v.bound_constants))
  CaseValue(v::Symbolic) = CaseValue(v.val isa Expr ? v.val : Expr(:block, v.val),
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

# from packages/Symbolic/Util.jl (putUniqElement; removed in the concept-placement pass, 2026),
# original author Gizem Sungu: gizem branch src/Util.jl. Push `element` unless it is already there
function putUniqElement(array::Array{Any}, element::Any)
    if length(findall( x -> x == element, array)) == 0
        push!(array, element)
    end
    return array
end

# consolidation step 1: fixed, it pushed the undefined name `element` instead of `e`
function putUniqElement(array::Array{Any}, elements::Array{Any})
    for e in elements
        if length(findall( x -> x == e, array)) == 0
            push!(array, e)
        end
    end
    return array
end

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
# (gizem's Init.createValue; renamed createCaseValue in the concept-placement pass, 2026: it
# builds a CaseValue, not the symbolic scalar Value, now Symbolic{D})
function createCaseValue(expr::Expr, bounds::Array{Symbol})
    return CaseValue(expr, getIndices(expr), bounds)
end

# deprecated alias of createCaseValue (gizem's name, Init.createValue)
const createValue = createCaseValue
