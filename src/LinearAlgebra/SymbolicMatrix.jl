
mutable struct SymbolicMatrix <: AbstractMatrix
	cases:: Array{Symbolics.Case}
	m::Number
	n::Number
end
