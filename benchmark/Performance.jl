
using BenchmarkTools
using Polynomials
using Oscar

include("../src/Vincent/Vincent.jl")
include("../src/Sturm/Sturm.jl")
include("DataSet.jl")
include("FileUtility.jl")

R, x = PolynomialRing(QQ, "x") 
vincentSolver = (cfs) ->  VincentModule.Vincent(Polynomial(cfs))
sturmSolver = (cfs) -> SturmModule.Sturm(Polynomial(cfs))
oscarSolver = (cfs) -> Oscar.roots(R(cfs),QQBar)


 function performanceSet(dict, type, cluster, solver:: Function)
    for index= 1:100
        coefs = DataSet.getPolynomialCoefficients(dict, type, cluster, index)
        #polynom = Polynomial(coefs)
        performanceSinglePolynomial(coefs, solver)
    end
end

function performanceSinglePolynomial(cfs, solver:: Function)
        intervals = solver(cfs)
end
 
function benchmarkSetGroup(sourceFile, polyTypes, degreeMin, degreeStep, degreeMax, bitSizeMin, bitSizeStep, bitSizeMax  )
    tString = join( polyTypes,"-")
    println("Benchmark test for set of polynomials t($tString)d($degreeMin:$degreeStep:$degreeMax)bs($bitSizeMin:$bitSizeStep:$bitSizeMax)")
    dict = DataSet.readJSONData(sourceFile)  
    suite = BenchmarkGroup()
    #R, x = PolynomialRing(QQ, "x")
    samp = 5
    sec = 2
    for type in polyTypes
        suite[type]= BenchmarkGroup()
        for degree = degreeMin:degreeStep:degreeMax
            for bitSize = bitSizeMin:bitSizeStep:bitSizeMax
                cluster = "$degree-$(bitSize)"
                categoryVincent = "$(cluster)v"
                detailedDesctiptionVincent = "$type-$categoryVincent"            
                suite[type][categoryVincent] = @benchmarkable performanceSet($dict, $type, $cluster, vincentSolver) samples=samp seconds=sec setup=(println($detailedDesctiptionVincent))
                categorySturm =  "$(cluster)s"
                detailedDesctiptionSturm = "$type-$categorySturm"  
                suite[type][categorySturm] = @benchmarkable performanceSet($dict, $type, $cluster, sturmSolver) samples=samp seconds=sec setup=(println($detailedDesctiptionSturm))
                categoryOscar =  "$(cluster)o"
                detailedDesctiptionOscar = "$type-$categoryOscar" 
                suite[type][categoryOscar] = @benchmarkable performanceSet($dict, $type, $cluster, oscarSolver) samples=samp seconds=sec setup=(println($detailedDesctiptionOscar))
            end
        end
    end
    results = run(suite)    
    BenchmarkTools.save("t($tString)d($degreeMin:$degreeStep:$degreeMax)bs($bitSizeMin:$bitSizeStep:$bitSizeMax).json",results)
end

function bencmarkSingle(sourceFile, type, degree, bitSize, index)
    dict = DataSet.readJSONData(sourceFile)  
    suite = BenchmarkGroup()
    samp = 5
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

#benchmarkSetGroup("ds.json", ["mig"], 20,1,20,  120,1,120)
function  tt()
    deg = 20
    bs = 130
    index=2
    bencmarkSingle("ds.json", "int", deg, bs, index)
    bencmarkSingle("ds.json", "rat", deg, bs, index)
    bencmarkSingle("ds.json", "irr", deg, bs, index)
    bencmarkSingle("ds.json", "coe", deg, bs, index)
    bencmarkSingle("ds.json", "mig", deg, bs, index)
end

#tt()
nn= time()

benchmarkSetGroup("ds.json", ["int","rat","irr","coe","mig"], 10,1,10,  80,5,130)
println("elapse time(s) $(time()-nn)")