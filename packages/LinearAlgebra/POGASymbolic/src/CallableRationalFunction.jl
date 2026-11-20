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
