module Init

	include("Structures.jl")
	using .Structures


	function createConstraint(e::Expr)
		symbols = Array{Symbol,1}(undef,0)
		for arg in e.args
			if arg isa Symbol
				push!(symbols, arg)
			end
		end
		return Structures.Constraint(e, symbols)
	end

	function createCondition(constraints::Structures.Constraint...)
		conditions = Array{Expr, 1}(undef,0)
		symbols = Array{Symbol, 1}(undef, 0)
		for constraint in constraints
			push!(conditions, constraint.expr)
			for sym in constraint.symbols
				if (length( findall( x -> x == sym, symbols)) == 0)
					push!(symbols,sym)
				end
			end
		end
		return Structures.Condition(conditions, symbols)
	end

end
