module Structures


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

end
