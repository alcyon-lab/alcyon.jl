
include("FileUtility.jl")
include("PolynomialWithRoots.jl")
include("RootGenerator.jl")
include("../src/PolynomialUtility/PolynomialUtility.jl") 

@enum PolyType int rat irr coe mig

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

