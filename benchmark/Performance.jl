
using BenchmarkTools
using Polynomials
using Oscar

include("../src/Vincent/Vincent.jl")
include("../src/Sturm/Sturm.jl")
include("DataSet.jl")
include("FileUtility.jl")

vincentSolver = (polynom) ->  VincentModule.Vincent(polynom)
sturmSolver = (polynom) -> SturmModule.Sturm(polynom)

 function performanceSet(dict, type, cluster, solver:: Function)
    for index= 1:10
        coefs = DataSet.getPolynomialCoefficients(dict, type, cluster, index)
        polynom = Polynomial(coefs)
        performanceSinglePolynomial(polynom, solver)
    end
end

function performanceSinglePolynomial(polynom:: Polynomial, solver:: Function)
        intervals = solver(polynom)
end

 
function benchmarkSetGroup(sourceFile, polyTypes, degreeMin, degreeStep, degreeMax, bitSizeMin, bitSizeStep, bitSizeMax  )
    dict = DataSet.readJSONData(sourceFile)  
    suite = BenchmarkGroup()
    samp = 1
    sec = 1
    for type in polyTypes
        suite[type]= BenchmarkGroup()
        for degree = degreeMin:degreeStep:degreeMax
            for bitSize = bitSizeMin:bitSizeStep:bitSizeMax
                cluster = "$degree-$(bitSize)"
                categoryV = "$(cluster)v"
                detailedDesctiptionVincent = "$type-$categoryV"            
                suite[type][categoryV] = @benchmarkable performanceSet($dict, $type, $cluster, vincentSolver) samples=samp seconds=sec setup=(println($detailedDesctiptionVincent))
                categoryS =  "$(cluster)s"
                detailedDesctiptionSturm = "$type-$categoryS"  
                suite[type][categoryS] = @benchmarkable performanceSet($dict, $type, $cluster, sturmSolver) samples=samp seconds=sec setup=(println($detailedDesctiptionSturm))
            end
        end
    end
    results = run(suite)
    tString = join( polyTypes,"-")
    BenchmarkTools.save("t($tString)d($degreeMin:$degreeStep:$degreeMax)bs($bitSizeMin:$bitSizeStep:$bitSizeMax).json",results)
end

function bencmarkSingle(sourceFile, type, degree, bitSize, index)
    dict = DataSet.readJSONData(sourceFile)  
    suite = BenchmarkGroup()
    samp = 1
    sec = 5
    cluster = "$degree-$(bitSize)"
    cfs = DataSet.getPolynomialCoefficients(dict, type, cluster, index)
    polynom = Polynomial(cfs)

    R, x = PolynomialRing(QQ, "x") 
    oscarPoly = R(cfs)
    
    suite["v"] = @benchmarkable performanceSinglePolynomial($polynom, vincentSolver) samples=samp seconds=sec 
    suite["s"] = @benchmarkable performanceSinglePolynomial($polynom, sturmSolver) samples=samp seconds=sec 
    suite["o"] = @benchmarkable Oscar.roots( $oscarPoly, QQBar) samples=samp seconds=samp 
    results = run(suite)
    outputFile = "t($type)d($degree)bs($bitSize)i($index)"
    BenchmarkTools.save("$outputFile.json",results)

    println("$outputFile \n $results")
end

#benchmarkSetGroup("ds.json", ["int","rat","irr","coe","mig"], 10,1,20,  100,1,100)

#benchmarkSetGroup("ds.json", ["mig"], 20,1,20,  120,1,120)
function  tt()
    deg = 10
    bs = 80
    index=2
    bencmarkSingle("ds.json", "int", deg, bs, index)
    bencmarkSingle("ds.json", "rat", deg, bs, index)
    bencmarkSingle("ds.json", "irr", deg, bs, index)
    bencmarkSingle("ds.json", "coe", deg, bs, index)
    bencmarkSingle("ds.json", "mig", deg, bs, index)
end

tt()