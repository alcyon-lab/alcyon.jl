# A Symbolics.jl rational function that can be called with values for its variables.
# Author: İsmail Tapan, POGASymbolic (POGA's `symbolic.jl` branch), src/CallableRationalFunction.jl.
# Consolidation step 1: kept here (it is a rational-function type, not cone code); a unified
# rational-function type is a later step.
using Symbolics

struct CallableRationalFunction
    expr::Num
    variables::Vector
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
