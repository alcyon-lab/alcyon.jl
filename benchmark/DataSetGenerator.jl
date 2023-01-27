using JSON
using Oscar
using Polynomials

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
    return c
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
            if (length(v)<pars["count"])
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
        println(key)
        if(key in types)            
            for d in dgs
                for b in vars["bs"]
                    cls = "$d-$b"
                    v = get(d2, cls, 0)
                    if(v!=0)                    
                        println("\t$cls \t\t $(length(v))") 
                    else
                        #println("\t$cls \t\t ****** empty") 
                    end
                end
            end
        end        
    end
end


function writeLog(textToLog, logFile="ds4/log.txt")
    rd = FileUtility.readFromFile(logFile)
    FileUtility.writeToFile(logFile,"$rd$textToLog")
end

pars = Dict(
"type"=> ["int", "rat", "irr", "coe", "mig", "mix"],
"deg"=>[10, 12, 15, 20, 30],
"bs"=>[50,70,100,150,200],
"alg"=>["v","s","o"],
"count"=>150
)
function getEmptyDictionary()
    dict =Dict()
    for tp in vars["type"]
        dict[tp] =Dict()
    end
    return dict
end
function getPolynom(dict, type, deg, bs, index)
    p = dict[type]["$deg-$bs"][index]
    return deserializeCoefficientVector(p)
end

function fillMixData(dict, degree, repeat,strType)
    RRing, x = PolynomialRing(QQ, "x") 
    count = 0
        for i=1:repeat            
            perc = floor(Int, degree/5)
            numBound = 10#2^(4)
            irrRoot = RootGenerator.generateIrrationalRoots(perc,numBound,4)
            p1 = PolynomialWithRoots.getPolynomialCoefficients(irrRoot)               
            intRoot = RootGenerator.generateIntegerRoots(perc,numBound,1)            
            p2 = PolynomialWithRoots.getPolynomialCoefficients(intRoot) 
            p3Oscar=rand(RRing, perc, -numBound: numBound)
            p3 = coefficients(p3Oscar)
            p4 = Polynomial(p1) * Polynomial(p2) *Polynomial(p3)
            cfsi = Polynomials.coeffs(p4)  
            deg = length(cfsi)-1
            remDeg = degree-deg
            degRat =perc
            if((remDeg-degRat)%2==1)
                degRat =degRat+1
            end
            ratRoot = RootGenerator.generateRationalRoots(degRat,numBound,1)
            p5 = PolynomialWithRoots.getPolynomialCoefficients(ratRoot)  

            halfDeg = floor(Int,(remDeg-degRat)/2)
            cr = RootGenerator.generateComplexRoots(halfDeg, numBound)
            p6 = PolynomialWithRoots.getPolynomialWitComplexRoots(cr)
            p7 = p4 * Polynomial(p5) * Polynomial(p6)
            cfs = Polynomials.coeffs(p7)
            bsPolynom = PolynomialUtility.getBitSizeOfVector(cfs)         
            #println(p7)   
            println("degree: $degree repeat: $i  bsPolynom: $bsPolynom dg: $(length(cfs)-1) ")          
            tryAddToDict(dict, cfs, strType)  &&  (count = count+1)        
        end    
    println("$count polynoms added to dataset") 
    return count 

end

function fillMignotteData(dict, degree, bitSize, repeat, strType)
    RRing, x = PolynomialRing(QQ, "x") 
    count = 0
        for i=1:repeat               
            cfs = getMignottePolynomial(RRing,degree,bitSize)  
            bsPolynom = PolynomialUtility.getBitSizeOfVector(cfs)            
            deg = length(cfs)-1   
            println("degree: $degree repeat: $i bsRoots: $bitSize  bsPolynom: $bsPolynom dg: $deg ")          
            tryAddToDict(dict, cfs, strType)  &&  (count = count+1)        
        end    
    println("$count polynoms added to dataset") 
    return count 
end

function fillJSONData(sourceFile) 
    js = FileUtility.readFromFile(sourceFile)
    dict = JSON.parse(js) #getEmptyDictionary() #
    d1 =[30]#,12,15,20,30]#,20,30]#,50,100]
    dt = "mix"
    repeat = 1000
    #bitSize = 100
    for degree in d1
        fillMixData(dict, degree,  repeat,  dt)
    end
    pritnDictTree(dict, [dt])
    FileUtility.writeToFile(sourceFile, JSON.json(dict))      
end

function fillCoeData(dict, degs, repeat, strType)
    RRing, x = PolynomialRing(QQ, "x") 
    count = 0
    for degree in degs
    bitSize = 100+1
        numBound = BigInt(2)^bitSize
        for i=1:repeat   
            p=rand(RRing, degree, -numBound: numBound)
            cfs = coefficients(p)  
            bsPolynom = PolynomialUtility.getBitSizeOfVector(cfs)            
            deg = length(cfs)-1   
            println("degree: $degree repeat: $i bsRoots:$bitSize  bsPolynom: $bsPolynom dg: $deg nb: $numBound")          
            tryAddToDict(dict, cfs, strType)  &&  (count = count+1)        
        end 
    end
   
    println("$count polynoms added to dataset") 
    return count 
end

function fillRootData(dict, degree, repeat, strType, rootGen:: Function)
    #RRing, x = PolynomialRing(QQ, "x") 
    count = 0
    lg = ceil(Int64,log2(degree))-1
    #for bitSize=lg:lg
        numBound = 100 #2 ^ bitSize
        bitSize = ceil(Int128,log2(numBound))
        for i=1:repeat             
            rootSet = rootGen(degree, numBound,5)            
            cfs = PolynomialWithRoots.getPolynomialCoefficients(rootSet) 
  
            bsPolynom = PolynomialUtility.getBitSizeOfVector(cfs)
            deg = length(cfs)-1   
            println("degree: $degree repeat: $i bsRoots:$bitSize  bsPolynom: $bsPolynom dg: $deg nb: $numBound")   

            tryAddToDict(dict, cfs, strType)  &&  (count = count+1) 
  
        end 
    detail = "t($strType)d($degree) fillRootData repeat:$repeat bsRoots:$bitSize $count polynoms added to ds4\n"   
    println(detail) 
    writeLog(detail)
    return count 
end
#fillJSONData("ds4/ds4.json")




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


