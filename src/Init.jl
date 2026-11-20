module Init

	include("Structures.jl")
	include("Types.jl")
	include("Util.jl")
	using .Structures
	using .Types
	using .Util


	function createConstraint(e::Expr)
		return Structures.Constraint(e, Types.getSymbols(e))
	end

	function createCondition(constraints::Structures.Constraint...)
		conditions = Array{Expr, 1}(undef,0)
		symbols = Array{Symbol, 1}(undef, 0)
		for constraint in constraints
			push!(conditions, constraint.expr)
			for sym in constraint.symbols
				if length(findall( x -> x == sym, symbols)) == 0
					push!(symbols,sym)
				end
			end
		end
		return Structures.Condition(conditions, symbols)
	end

	function createIndexSet(conditions::Structures.Condition...)
		indexset_conditions = Array{Structures.Condition, 1}(undef,0)
		dimensions = Array{Symbol, 1}(undef, 0)
		for condition in conditions
			push!(indexset_conditions, condition)
			for symbol in Types.getIndices(condition.symbols)
				if length(findall( x -> x == symbol, dimensions)) == 0
					push!(dimensions, symbol)
				end
			end
		end
		return Structures.IndexSet(indexset_conditions, length(dimensions))
	end

	function createValue(expr::Expr, bounds::Array{Symbol})
		return Structures.Value(expr, Types.getIndices(expr), bounds)
	end

end
