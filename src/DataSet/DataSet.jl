module DataSet
using Polynomials
using StringBuilders
using Oscar
using JSON

include("../File/FileUtility.jl")
include("PolynomialWithRoots.jl")
include("RootGenerator.jl")

@enum WithRoots int rat irr coe mig
#=
mutable struct TestSet
    list#:: Vector{PolynomialWithRoots.TestPolynomial}
    sSet:: String
end
#=
function randomPoly(count:: Int, degree::Int, numBound:: Int, denBound:: Int,  indexLimit:: Int)
    coeffs= PolynomialWithRoots.generateCoeffs(degree, numBound)
    polynom = Polynomial(coeffs)
    return PolynomialWithRoots.getTestPolynomial( polynom, Set{Vector{Rational}}() )
end

function rootedPoly(count:: Int, degree::Int, numBound:: Int, denBound:: Int,  indexLimit:: Int)
    roots= PolynomialWithRoots.generateRoots(degree, numBound, denBound, indexLimit)
    return PolynomialWithRoots.getTestPolynomial( PolynomialWithRoots.getPolynomialwithRoots(roots), roots )    
end=#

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



function _oscarPolyToString(f)
    roots = Oscar.roots(f,QQBar)
    sPolynom = join(map(item -> "$(item)//1", coefficients(f)),", ")
    rs = []    
    println(f)
    for j=1:length(roots)
        r= roots[j]
        if(isreal(r) && occursin(r"Root\s.+\sof", string(r)))
            println(j,"- ",r)
            extr = match(r"(?<=Root\s).+(?=\sof)",string(r)).match
            fl = parse(BigFloat, extr)
            #println(fl)
            r = Rational(fl)
            if(r in rs)
            #    println(rs, " new append: \n" ,r)
            end
            push!(rs, r)              
        end        
    end    
    sRoots = join(map(item -> "($(item))^(1//1)", rs),", ")      
    #return string("{$(sPolynom)\n$(sRoots)}\n\n")
end
function oscarPolyToString(f)
    return join(map(item -> "$(item)//1", coefficients(f)),", ")
end

function writeRandomCoefficientSet(count:: Int, degree:: Int, bitSize:: Int)
    sb= StringBuilder()
    R, x = PolynomialRing(ZZ, "x")
    for i=1:count
        f = getRandomIntegerCoefficientPolynomial(R, degree, bitSize)    
        append!(sb, oscarPolyToString(f))
    end
    println(String(sb))   
end


function writeMignotteSet(count:: Int, degree:: Int, bitSize::Int)
    sb= StringBuilder()  
    S, x = PolynomialRing(ZZ, "x") 
    aBound = 2^bitSize 
    for i=1:count
        #degree = PolynomialWithRoots.integerGenerator(dBound,3)
        a = PolynomialWithRoots.integerGenerator(aBound,2)
        f = getMignottePolynomial(S, degree, a)
        append!(sb, string(oscarPolyToString(f),"\n"))
    end
    println(String(sb))
end
=#
function getPolynomialBitSize(p)
    cs = coefficients(p) 
    maxSize = getCoefficientBitSize(cs[1])
    for i=2:lastindex(cs)
        bsi = getCoefficientBitSize(cs[i])
        bsi> maxSize && (maxSize=bsi)
    end
    return maxSize
end

function getCoefficientBitSize(num)
    (num==0) && return 0
    r = Rational(num//1)
    return floor(Int,log2(abs(numerator(r)))+ log2(abs(denominator(r))))
end

function getRandomIntegerCoefficientPolynomial(pRing, degree:: Int, bitSize:: Int)
    coeffBound = 2^bitSize
    p=rand(pRing, degree, -coeffBound: coeffBound)
    return (p, coe::WithRoots)
end

function getMignottePolynomial(pRing, degree, bitSize)
    aBound = 2^bitSize
    a = RootGenerator.integerGenerator(aBound,2)
    c = zeros(Int64,degree+1)
    c[1] = -2
    c[2] = 4*a
    c[3] = -2*a*a
    c[degree+1] = 1
    return pRing(c), mig::WithRoots
end

function getPolynomWithRoots(pRing, degree:: Int, bitSize::Int, type:: WithRoots)
    numBound = 2^(bitSize)
    denBound = 1
    indexBound = 1
    if(type== int::WithRoots)
        println("int")
        numBound = 2^(bitSize-6)
    elseif(type== rat::WithRoots)
        println("rat")
        numBound = 2^(bitSize-8)
        denBound = numBound
    elseif(type == irr::WithRoots)
        println("irr")
        numBound = 2^(bitSize)
        indexBound = 5
    end
    println("numBound: $numBound, $type")
    set = RootGenerator.generateUniqueRoots(degree, numBound, denBound, indexBound)
    cf = PolynomialWithRoots.getPolynomialCoefficients(set) 
    return pRing(cf), type
end

function serializeOscarPolynom(polynom)   
    return  join(map( item -> string(item) ,Oscar.coefficients(polynom)),", ")
end

function addToDict(dict,p,t)
    deg = Oscar.degree(p)
    bitSize = getPolynomialBitSize(p)
    ds = "$deg-$bitSize"
    di= get(dict, string(t),0)
    v = get(di, ds, 0)
    if v!=0        
        push!(v, serializeOscarPolynom(p))
    else
        di[ds] = [ serializeOscarPolynom(p)]
    end
end


function updateJSON()
    sourceFile = "dict1.json"
    js = FileUtility.readFromFile(sourceFile)
    d = JSON.parse(js)
    degree = 10
    bitSize = 10
    R, x = PolynomialRing(QQ, "x") 
    S, x = PolynomialRing(ZZ, "x") 
    for i=1:100
    p1, t1 = getPolynomWithRoots(R, degree, bitSize, int::WithRoots)
    p2, t2 = getPolynomWithRoots(R, degree, bitSize, rat::WithRoots)
    p3, t3 = getPolynomWithRoots(R, degree, bitSize, irr::WithRoots)
    p4, t4 = getRandomIntegerCoefficientPolynomial(S, degree, bitSize)
    p5, t5 = getMignottePolynomial(S, degree, bitSize)
    addToDict(d,p1,t1)
    addToDict(d,p2,t2)
    addToDict(d,p3,t3)
    addToDict(d,p4,t4)
    end    
    jSonString = JSON.json(d)
    FileUtility.writeToFile(sourceFile,jSonString)    
end

end

#DataSet.writeRandomCoefficientSet(30, 10, 10)
#DataSet.writeMignotteSet(10,20,10)
#DataSet.getMignottePolynomial(20,18)
DataSet.updateJSON()




