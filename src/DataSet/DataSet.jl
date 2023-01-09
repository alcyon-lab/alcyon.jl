module DataSet
using Polynomials
using StringBuilders

include("PolynomialWithRoots.jl")


mutable struct TestSet
    list:: Vector{PolynomialWithRoots.TestPolynomial}
    sSet:: String
end


function getSet(count:: Int, degree::Int, numBound:: Int, denBound:: Int,  indexLimit:: Int )
    vec= Vector{PolynomialWithRoots.TestPolynomial}()
    sb= StringBuilder()
    for i=1:count
        roots= PolynomialWithRoots.generateRoots(degree, numBound, denBound, indexLimit)
        tp= PolynomialWithRoots.getTestPolynomial( PolynomialWithRoots.getPolynomialwithRoots(roots), roots )
        push!(vec,tp)
        append!(sb, string("{",tp.sPolynom, "\n", tp.sRoots,"}\n\n"))
    end
    ts= TestSet(vec,String(sb))
    return ts    
end

function getSet(read:: AbstractString)
    #read = FileUtility.readFromFile(fileName)
    spl = split(read,"\n\n")
    vec= Vector{PolynomialWithRoots.TestPolynomial}()
    for i=1:lastindex(spl)
        if(length(spl[i])>2)
            tp= PolynomialWithRoots.getTestPolynomial(spl[i])
            push!(vec, tp)
        end
    end
    return TestSet(vec,read)
end

end







