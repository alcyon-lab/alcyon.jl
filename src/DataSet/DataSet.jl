module DataSet
using Polynomials
using StringBuilders
using Oscar
using JSON

include("../File/FileUtility.jl")
include("PolynomialWithRoots.jl")
include("RootGenerator.jl")
include("../PolynomialUtility/PolynomialUtility.jl") 

T = BigInt

#rootToString = (root::Vector) -> string("(",root[1],")^(",root[2],")")

RegexRational=r"[+-]?\d+[//]+\d+"
isInteger = (str::AbstractString) -> occursin(r"[+-]?\d", str)
isRational = (str::AbstractString) -> occursin(RegexRational, str)
parseRational = (str::AbstractString) -> (spl= split(string(match(RegexRational,str).match),"//"); return parseInteger(spl[1]) // parseInteger(spl[2])) 
parseInteger = (str::AbstractString) ->  parse(T, strip(str))


@enum PolyType int rat irr coe mig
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
    coeffBound = BigInt(2)^(bitSize+1)
    p=rand(pRing, degree, -coeffBound: coeffBound)
    return (p, coe::PolyType)
end

function getMignottePolynomial(pRing, degree, bitSize)
    aBound = BigInt(2)^bitSize
    a = RootGenerator.integerGenerator(aBound,2)
    c = zeros(BigInt,degree+1)
    c[1] = -2
    c[2] = 4*a
    c[3] = -2*a*a
    c[degree+1] = 1
    return pRing(c), mig::PolyType
end

function serializeOscarPolynom(polynom)   
    return  join(map( item -> string(item) ,Oscar.coefficients(polynom)),", ")
end

function tryAddToDict(dict, p, t)   
    bitSize = getPolynomialBitSize(p)
    if(bitSize>130 || bitSize<80)
       return false
    end
    deg = Oscar.degree(p)
    ds = "$deg-$bitSize"
    di= get(dict, string(t),0)
    v = get(di, ds, 0)
    if v!=0   
        if (length(v)<100)
            push!(v, serializeOscarPolynom(p))
            return true
        end 
    else
        di[ds] = [serializeOscarPolynom(p)]
        return true
    end
    return false
end

function fillMignotteData(dict, degree, repeat)
    ZRing, x = PolynomialRing(ZZ, "x") 
    count = 0
    for bitSize=10:100
        for i=1:repeat   
            polynom, type = getMignottePolynomial(ZRing, degree, bitSize)        
            tryAddToDict(dict, polynom, type)  &&  (count = count+1)        
        end 
    end     
    return count 
end

function fillRandomCoefficientData(dict,degree,repeat)
    RRing, x = PolynomialRing(QQ, "x") 
    count = 0
    for bitSize=40:120
        for i=1:repeat   
            polynom, type = getRandomIntegerCoefficientPolynomial(RRing, degree, bitSize)        
            tryAddToDict(dict, polynom, type)  &&  (count = count+1)        
        end 
    end     
    return count 
end
function fillIrrationalRootData(dict, degree, repeat)
    RRing, x = PolynomialRing(QQ, "x") 
    count = 0
    for bitSize=10:100
        numBound = BigInt(2) ^ bitSize
        denBound = 1
        indeBound = 5
        for i=1:repeat             
            set = RootGenerator.generateUniqueRoots(degree, numBound, denBound, indeBound)
            polynom = RRing(PolynomialWithRoots.getPolynomialCoefficients(set))  
            type = irr::PolyType     
            tryAddToDict(dict, polynom, type)  &&  (count = count+1)        
        end 
    end     
    return count 
end
function fillRationalRootData(dict, degree, repeat)
    RRing, x = PolynomialRing(QQ, "x") 
    count = 0
    for bitSize=3:15
        numBound = 2 ^ bitSize
        denBound = numBound
        indexBound = 1
        for i=1:repeat             
            set = RootGenerator.generateUniqueRoots(degree, numBound, denBound, indexBound)
            polynom = RRing(PolynomialWithRoots.getPolynomialCoefficients(set))  
            type = rat::PolyType 
            #println(getPolynomialBitSize(polynom))    
            tryAddToDict(dict, polynom, type)  &&  (count = count+1)        
        end 
    end     
    return count 
end

function fillIntegerRootData(dict, degree, repeat)
    RRing, x = PolynomialRing(QQ, "x") 
    count = 0
    for bitSize=4:15
        numBound = 2 ^ bitSize
        denBound = 1
        indexBound = 1
        for i=1:repeat             
            set = RootGenerator.generateUniqueRoots(degree, numBound, denBound, indexBound)
            polynom = RRing(PolynomialWithRoots.getPolynomialCoefficients(set))  
            type = int::PolyType     
            tryAddToDict(dict, polynom, type)  &&  (count = count+1)        
        end 
    end     
    return count 
end

function pritnDictTree(dict)
    for (key, value) in dict
        println(key)
        for (k2, v2) in value
            println("\t$k2\t $(length(v2))")            
        end
    end
end
function printDataOfDegree(dict, degree, fromBitSize, toBitSice)
    ss = ["int", "rat", "irr", "coe", "mig"]
    for (j, item) in enumerate(ss)            
        print("\t$(item)")
    end
    print("\n")
    for i=fromBitSize:toBitSice
        cl= "$degree-$i"
        print(cl)
        for (j, item) in enumerate(ss)            
            print("\t$(getClusterLength(dict, item, cl)) ")
        end
        print("\n")
    end
end


function fillJSONData(sourceFile)    
    js = FileUtility.readFromFile(sourceFile)
    dict = JSON.parse(js)
    #dg = [10,11,12,13,14,15,16,17,18,19,20]
    dg = [20]
    for i =1:lastindex(dg)
        degree = dg[i]
        println("degree:$degree")
        count =0
        count = count + fillMignotteData(dict,degree,500)
        count = count + fillRandomCoefficientData(dict,degree,1000)
        count = count + fillIrrationalRootData(dict, degree,1000)
        count = count + fillRationalRootData(dict, degree,5000)
        count = count + fillIntegerRootData(dict, degree,5000)
        println("$count added")
        printDataOfDegree(dict,degree,79,131)
    end
    FileUtility.writeToFile(sourceFile, JSON.json(dict))  
end


parseCoefficient = (s::AbstractString) -> isRational(s) ? parseRational(s) : (isInteger(s) ? (parseInteger(s)//1) : nothing)
parsePolynomial = (s::AbstractString) -> map( item -> parseCoefficient(item) , split(s, ","))

function getCluster(dict, type, cluster)
    R, x = PolynomialRing(QQ, "x") 
    t = get(dict, type, 0)
    if(t != 0)
        return get(t, cluster, [])
    end
end

function getClusterLength(dict, type, cluster)
    return length(getCluster(dict,type,cluster))
end

function getPolynomialCoefficients(dict, type, cluster, index)
    cl = getCluster(dict,type,cluster)
    return parsePolynomial(cl[index])
end


function readJSONData(sourceFile)
    js = FileUtility.readFromFile(sourceFile)
    dict = JSON.parse(js)
    return dict
    #println(Polynomial(getPolynomialCoefficients(dict,"mig","15-83",1)))   

    #checkAllDataset(dict, (cf) -> PolynomialUtility.isSquareFree(Polynomial(cf)) )
end

function checkAllDataset(dict, checker:: Function)
    # !! LONG RUNNING FUNCTION. ALREADY CHECKED FOR "ds.json". !!
    for type in ["int", "rat", "irr", "coe", "mig"]
        println(type)
        for degree =10:20
            println("degree: $degree")
            for bitSize=80:130    
                cluster = getCluster(dict, type, "$degree-$bitSize")
                for (i, ci) in  enumerate(cluster)
                    coeffVector = parsePolynomial(ci)
                    if(!checker(coeffVector))
                        println("NOT SQUARE FREE type:$type degree:$degree bitSize:$bitSize index:$i")
                        println(coeff)
                        return false
                    end
                end
            end
        end
    end
    return true
end

function demofunction()
    dict = readJSONData("ds.json")
    cfs = getPolynomialCoefficients(dict,"rat","20-130",1)
    println(cfs)
end

end
#DataSet.readJSONData("ds.json")
#DataSet.demofunction()

#DataSet.fillJSONData("ds.json")





