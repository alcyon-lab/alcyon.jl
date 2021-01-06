module IMatrix


   mutable struct Constraint
     expr::Expr
     symbols::Array{Base.Symbol}
   end

   mutable struct Condition
     system::Array{Expr}
     symbols::Array{Base.Symbol}
   end


   mutable struct IndexSet
     conditions::Array{Condition}
     dimension::Int16 # how many indices, typically 2 --> i,j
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

   mutable struct SymbolicMatrix
		 cases:: Array{Case}
		 m::Number
		 n::Number
	end



	function createConstraint(e::Expr)
		symbols = Array{Symbol,1}(undef,0)
		for arg in e.args
			if arg isa Symbol
				push!(symbols, arg)
			end
		end
		return Constraint(e, symbols)
	end

	function createCondition(constraints::Constraint...)
		conditions = Array{Expr, 1}(undef,0)
		symbols = Array{Symbol, 1}(undef, 0)
		for constraint in constraints
			push!(conditions, constraint.expr)
		end
		return Condition(conditions, symbols)
	end

	constraint1 = createConstraint(:(i >= 4))
	constraint2 = createConstraint(:(j<=6))
	constraint3 = createConstraint(:(i == j))
	condition1 = createCondition(constraint1, constraint2)

end
