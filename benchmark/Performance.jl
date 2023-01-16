
using BenchmarkTools
using Polynomials

include("../src/Vincent/Vincent.jl")
include("../src/Sturm/Sturm.jl")
include("DataSet.jl")
include("FileUtility.jl")

vincentSolver = (polynom) ->  VincentModule.Vincent(polynom)
sturmSolver = (polynom) -> SturmModule.Sturm(polynom)

 function performanceSet(dict, type, cluster, solver:: Function)
    for index= 1:100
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
    for type in polyTypes
        suite[type]= BenchmarkGroup()
        for degree = degreeMin:degreeStep:degreeMax
            for bitSize = bitSizeMin:bitSizeStep:bitSizeMax
                cluster = "$degree-$(bitSize)"
                categoryV = "$(cluster)v"
                #suite[type][categoryV] = @benchmarkable performanceSet($dict, $type, $cluster, vincentSolver) samples=10 seconds=10 setup=(println($categoryV))
                categoryS =  "$(cluster)s"
                suite[type][categoryS] = @benchmarkable performanceSet($dict, $type, $cluster, sturmSolver) samples=10 seconds=10 setup=(println($categoryS))
            end
        end
    end
    results = run(suite)
    tString = join( polyTypes,"-")
    BenchmarkTools.save("t($tString)d($degreeMin:$degreeStep:$degreeMax)bs($bitSizeMin:$bitSizeStep:$bitSizeMax).json",results)
end


#benchmarkSetGroup("ds.json", ["int","rat","irr","coe","mig"], 10,1,20,  100,1,100)

