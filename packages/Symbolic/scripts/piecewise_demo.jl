# Demo of the index-set constructors of alcyon.Symbolic.
#
# Author: Gizem Sungu (gizemsungu), `gizem` branch of alcyon-lab/alcyon.jl, 2021 (src/Test.jl,
# which included the standalone src/Init.jl). Consolidation step 1: moved here and rewritten
# against alcyon.Symbolic (`Init.createX` -> `Symbolic.createX`); the demo module was renamed
# from `Test` (which shadowed the Test standard library) to `SymbolicDemo`. Concept-placement
# pass (2026): renamed from gizem_demo.jl; `createValue` is `createCaseValue`.
module SymbolicDemo
using alcyon
const Symbolic = alcyon.Symbolic

constraint1 = Symbolic.createConstraint(:(i >= 4))
constraint2 = Symbolic.createConstraint(:(j<=6))
constraint3 = Symbolic.createConstraint(:(i == j))
condition1 = Symbolic.createCondition(constraint1, constraint2)
println(condition1)
indexSet1 = Symbolic.createIndexSet(condition1)
println(indexSet1)
value = Symbolic.createCaseValue(:(i+j==10), [:m, :n])
println(value)


end
