mutable struct IndexSet
  conditions::Array{Symbolics.Condition}
  dimension::Int16 # how many indices, typically 2 --> i,j
end

# TODO
function simplify(IS::IndexSet)
  return IS
end
