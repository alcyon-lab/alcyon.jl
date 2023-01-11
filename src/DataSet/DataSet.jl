module DataSet
using Polynomials
using StringBuilders
using Oscar

include("PolynomialWithRoots.jl")


mutable struct TestSet
    list:: Vector{PolynomialWithRoots.TestPolynomial}
    sSet:: String
end
#=
function randomPoly(count:: Int, degree::Int, numBound:: Int, denBound:: Int,  indexLimit:: Int)
    coeffs= PolynomialWithRoots.generateCoeffs(degree, numBound)
    polynom = Polynomial(coeffs)
    return PolynomialWithRoots.getTestPolynomial( polynom, Set{Vector{Rational}}() )
end=#

function rootedPoly(count:: Int, degree::Int, numBound:: Int, denBound:: Int,  indexLimit:: Int)
    roots= PolynomialWithRoots.generateRoots(degree, numBound, denBound, indexLimit)
    return PolynomialWithRoots.getTestPolynomial( PolynomialWithRoots.getPolynomialwithRoots(roots), roots )    
end

function getSet(count:: Int, degree::Int, numBound:: Int, denBound:: Int,  indexLimit:: Int, tpGenerator:: Function)
    vec= Vector{PolynomialWithRoots.TestPolynomial}()
    sb= StringBuilder()
    for i=1:count
        tp = tpGenerator(count, degree, numBound, denBound,  indexLimit)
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

function writeRandomCoefficientSet(count:: Int, degree:: Int, bitSize:: Int)
    #S, x = PolynomialRing(QQ, "x")
    sb= StringBuilder()
    coeffBound = bitSize^2
    R, x = PolynomialRing(ZZ, "x")
        for i=1:count
        f = rand(R, degree, -coeffBound: coeffBound)     
        roots = Oscar.roots(f,QQBar)
        sPolynom = join(map(item -> "$(item)//1", coefficients(f)),", ")
        rs = []    
        for j=1:length(roots)
            r= roots[j]
            if(isreal(r) && occursin(r"Root\s.+\sof", string(r)))
                extr = match(r"(?<=Root\s).+(?=\sof)",string(r)).match
                f = parse(Float64, extr)
                r = Rational(f)
                push!(rs, r)              
            end        
        end
        sRoots = join(map(item -> "($(item))^(1//1)", rs),", ")  
        append!(sb, string("{$(sPolynom)\n$(sRoots)}\n\n"))
    end
    println(String(sb))   
end

end

#DataSet.writeRandomCoefficientSet(100, 20, 10)







