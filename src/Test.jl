module Test
include("Init.jl")
using .Init

constraint1 = Init.createConstraint(:(i >= 4))
constraint2 = Init.createConstraint(:(j<=6))
constraint3 = Init.createConstraint(:(i == j))
condition1 = Init.createCondition(constraint1, constraint2)
println(condition1)
indexSet1 = Init.createIndexSet(condition1)
println(indexSet1)
value = Init.createValue(:(i+j==10), [:m, :n])
println(value)


end
