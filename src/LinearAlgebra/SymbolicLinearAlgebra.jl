using ..Symbolics

mutable struct SymbolicMatrix <: Matrix
	cases:: Array{Symbolics.Case}
	m::Number
	n::Number
end
