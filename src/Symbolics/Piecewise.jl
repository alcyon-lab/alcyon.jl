mutable struct Constraint
    expr::Expr
    symbols::Array{Base.Symbol}
  end
  
  mutable struct CaseCondition
    system::Array{Constraint}
    symbols::Array{Base.Symbol}
  end
  
  mutable struct CaseValue
    expr::Expr
    free_variables::Array{Base.Symbol}
    bound_constants::Array{Base.Symbol}
  end
  
  mutable struct IndexSet
    conditions::Array{CaseCondition}
    dimension::Int16 # how many indices, typically 2 --> i,j
  end
  
  mutable struct Case
    value::CaseValue
    indices::IndexSet
  end
  
  
  
  # TODO
  function simplify(IS::IndexSet)
    return IS
  end