# A Symbolics.jl rational function that can be called with values for its variables.
# Author: İsmail Tapan, POGASymbolic (POGA's `symbolic.jl` branch), src/CallableRationalFunction.jl.
# Consolidation step 1: kept here (it is a rational-function type, not cone code).
# Consolidation step 4: a thin wrapper of the unified type alcyon.Algebra.RationalGeneratingFunction
# (packages/Algebra/rational_functions.jl): CallableRationalFunction(gf, x) is its Symbolics
# expression (`to_expression`) in the variables x; `gf` keeps the exact generating function (or
# `nothing` when the wrapper was built from an expression).
using Symbolics

"""
    CallableRationalFunction(gf::RationalGeneratingFunction, variables)
    CallableRationalFunction(expr::Num, variables)

A Symbolics.jl rational function `expr` in `variables` that can be called with values,
`p(x1, x2, ...)` (İsmail Tapan, POGASymbolic). Built from an exact
`alcyon.Algebra.RationalGeneratingFunction` it keeps it (`gf`; `RationalGeneratingFunction(p)`
returns it).
"""
struct CallableRationalFunction
    expr::Num
    variables::Vector
    gf::Union{Nothing,RationalGeneratingFunction}
end
CallableRationalFunction(expr, variables) = CallableRationalFunction(expr, collect(variables), nothing)
CallableRationalFunction(gf::RationalGeneratingFunction, variables) =
    CallableRationalFunction(Num(to_expression(gf, variables)), collect(variables), gf)

"""
    RationalGeneratingFunction(p::CallableRationalFunction)

The exact generating function a CallableRationalFunction was built from (consolidation
step 4).
"""
function Algebra.RationalGeneratingFunction(p::CallableRationalFunction)
    p.gf === nothing && throw(ArgumentError("this CallableRationalFunction was built from an expression"))
    return p.gf
end

function (p::CallableRationalFunction)(x...)
    vars = Dict()
    for (i, var) in enumerate(p.variables)
        if i <= length(x)
            vars[var] = x[i]
        end
    end
    # println("Substituding $vars")
    return Symbolics.substitute(p.expr, vars)
end
