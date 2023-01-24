using JSON
using Oscar

include("FileUtility.jl")
include("PolynomialWithRoots.jl")
include("RootGenerator.jl")
include("../src/PolynomialUtility/PolynomialUtility.jl") 


#@enum PolyType int rat irr coe mig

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
            tryAddToDict(dict, polynom, type)  &&  (count = count+1)        
        end 
    end     
    return count 
end
function serializeCoefficientVector(cfs)   
    return  join(map( item -> string(item) ,cfs),", ")
end
function deserializeCoefficientVector(cfs)   
    return   map( i-> parse(BigInt, strip(i))  ,split(cfs,","))
end

function isInSet(deg, bs)
    return (deg in vars["deg"] && bs in vars["bs"])
end
function tryAddToDict(dict, cfs, type)   
    bitsize = PolynomialUtility.getBitSizeOfVector(cfs)
    deg = length(cfs)-1
    ds = "$deg-$bitsize"
    #println("out: $ds")
    if(isInSet(deg, bitsize))   
        println("ins: $ds")     
        di= get(dict, type,0)
        v = get(di, ds, 0)
        if v!=0   
            if (length(v)<100)
                push!(v, serializeCoefficientVector(cfs))
                return true
            end 
        else
            di[ds] = [serializeCoefficientVector(cfs)]
            return true
        end
        return false
    else
        #println("not in set $ds")
        return false
    end 
end
function pritnDictTree(dict, types=vars["typ"], dgs =vars["deg"])
    for (key, d2) in dict
        if(key in types)
            println(key)
        for d in dgs
            for b in vars["bs"]
                cls = "$d-$b"
                v = get(d2, cls, 0)
                if(v!=0)                    
                    println("\t$cls \t $(length(v))") 
                end
            end
        end
        end        
    end
end

function fillRootData(dict, degree, repeat, strType, rootGen:: Function)
    #RRing, x = PolynomialRing(QQ, "x") 
    count = 0
    lg = ceil(Int64,log2(degree))-1
    for bitSize=lg:lg
        numBound = 300000000000000000000#2 ^ bitSize
        for i=1:repeat             
            rootSet = rootGen(degree, numBound)
            #println(rootSet)
            
            cfs = PolynomialWithRoots.getPolynomialCoefficients(rootSet)     
            bsPolynom = PolynomialUtility.getBitSizeOfVector(cfs)
            deg = length(cfs)-1   
            println("degree: $degree repeat: $i bsRoots:$bitSize  bsPolynom: $bsPolynom dg: $deg nb: $numBound")          
            tryAddToDict(dict, cfs, strType)  &&  (count = count+1)        
        end 
    end    
    println("$count polynoms added to dataset") 
    return count 
end
vars = Dict("typ"=> ["int", "rat", "irr", "coe", "mig", "mix"],
"deg"=>[10, 15, 20, 30, 50, 100],
"bs"=>[50,70,100,150,200,500,1000],
"alg"=>["v","s","o"]
)
function getEmptyDictionary()
    dict =Dict()
    for tp in vars["typ"]
        dict[tp] =Dict()
    end
    return dict
end
function getPolynom(dict, type, deg, bs, index)
    p = dict[type]["$deg-$bs"][index]
    return deserializeCoefficientVector(p)
end
function fillJSONData(sourceFile) 
    js = FileUtility.readFromFile(sourceFile)
    dict = JSON.parse(js)
  
    for degree in [15]
        fillRootData(dict, degree, 500, "int", RootGenerator.generateIntegerRoots )
    end
    pritnDictTree(dict,["int"],[15])
    FileUtility.writeToFile(sourceFile, JSON.json(dict))      
end

fillJSONData("ds3.json")




#= 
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
end =#


