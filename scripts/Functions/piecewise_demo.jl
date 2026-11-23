# Demo of the index-set constructors of alcyon.Functions (the piecewise structures; in
# alcyon.Symbolic until 2026, scripts/Symbolic/piecewise_demo.jl, then briefly in
# scripts/LinearAlgebra/, moved here with git mv).
#
# Author: Gizem Sungu (gizemsungu), `gizem` branch of alcyon-lab/alcyon.jl, 2021 (src/Test.jl,
# which included the standalone src/Init.jl). Consolidation step 1: moved here and rewritten
# against alcyon.Symbolic (`Init.createX` -> `Pw.createX`); the demo module was renamed
# from `Test` (which shadowed the Test standard library) to `SymbolicDemo`. Concept-placement
# pass (2026): renamed from gizem_demo.jl; `createValue` is `createCaseValue`. 2026: the
# constructors are in alcyon.Functions (`Pw.createX`).
module SymbolicDemo
using alcyon
const Pw = alcyon.Functions   # the piecewise structures

constraint1 = Pw.createConstraint(:(i >= 4))
constraint2 = Pw.createConstraint(:(j<=6))
constraint3 = Pw.createConstraint(:(i == j))
condition1 = Pw.createCondition(constraint1, constraint2)
println(condition1)
indexSet1 = Pw.createIndexSet(condition1)
println(indexSet1)
value = Pw.createCaseValue(:(i+j==10), [:m, :n])
println(value)


end
