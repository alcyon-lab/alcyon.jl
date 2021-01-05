
mutable struct Constraint
  expr::Expr
  symbols::Array{Base.Symbol}
end


mutable struct Condition
  system::Array{Constraint}
  symbols::Array{Base.Symbol}
end

mutable struct Value
  expr::Expr
  free_variables::Array{Base.Symbol}
  bound_constants::Array{Base.Symbol}
end

mutable struct Case
  value::Value
  indices::IndexSet
end
