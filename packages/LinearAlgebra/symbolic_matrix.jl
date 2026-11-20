# A matrix given by cases. gizem's Structures.SymbolicMatrix (Gizem Sungu, `gizem` branch,
# src/Structures.jl: same fields, not a subtype of AbstractMatrix) is merged into this one
# (consolidation step 1).
mutable struct SymbolicMatrix <: AbstractMatrix
	cases:: Array{Symbolic.Case}
	m::Number
	n::Number
end
