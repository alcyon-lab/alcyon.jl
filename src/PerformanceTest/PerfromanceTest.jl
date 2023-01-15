module Performance
using BenchmarkTools
using Polynomials

include("../IntervalCheck/IntervalCheck.jl")
include("../Vincent/Vincent.jl")
include("../Sturm/Sturm.jl")
include("../DataSet/DataSet.jl")
include("../File/FileUtility.jl")

#=
function performanceSet(set, solver:: Function)
    for i= 1:lastindex(set.list)
        performanceSinglePolynomial(set.list[i].polynom, solver)
    end
end

function performanceSinglePolynomial(polynom:: Polynomial, solver:: Function)
        intervals = solver(polynom)
end

function performanceSetVincent(dataSet)
    performanceSet(dataSet, IntervalModule.vincentSolver)
end

function performanceSetSturm(dataSet)
    performanceSet(dataSet, IntervalModule.sturmSolver)
end


function checkSetCorrect(set::DataSet.TestSet, solver::Function)
    for i= 1:lastindex(set.list)        
        if(!IntervalModule.checkRootsCorrect(set.list[i].polynom, set.list[i].roots, solver))  
            return false
        end   
    end
    return true    
end

function fileToSet(fileName:: AbstractString):: DataSet.TestSet 
    return DataSet.getSet(FileUtility.readFromFile(fileName))
end

function generateAndSaveDataSet(count:: Int, degree::Int, numBound:: Int, denBound:: Int,  indexBound:: Int, prefix:: AbstractString)
    fileName ="dataset/$(prefix)_$(count)_$(degree)_$(numBound)_$(denBound)_$(indexBound).txt"    
    fun = (prefix!="rand") ? DataSet.rootedPoly : DataSet.randomPoly
    setData = DataSet.getSet(count, degree, numBound, denBound, indexBound, fun) 
    FileUtility.writeToFile(fileName , setData.sSet) 
    return fileName      
end



types = ["int","rat","irr"] 
degreeLower = 10
degreeUpper = 20
count = 100
numBound = 20
rootDegree = 5
function createSetGroup()       
    for j = 1: lastindex(types)
        for degree = degreeLower:degreeUpper
            denBound =  (j==1) ?  1 : numBound
            indexBound = (j<3) ?  1 : rootDegree
            fileName = generateAndSaveDataSet(count, degree, numBound, denBound, indexBound, types[j])
            println(fileName)            
            isCorrect = performanceFile(fileName)
            if(!isCorrect)
                println("INCORRECT") 
                return
            end
        end
    end
end
=#
 function benchmarkSetGroup()
    suite = BenchmarkGroup()
        for j = 1: lastindex(types)
        suite[types[j]]= BenchmarkGroup()
        for degree = degreeLower:degreeUpper
            denBound =  (j==1) ?  1 : numBound
            indexBound = (j<3) ?  1 : rootDegree
            fileName ="dataset/$(types[j])_$(count)_$(degree)_$(numBound)_$(denBound)_$(indexBound).txt" 
            dataSet = Performance.fileToSet(fileName)
            println(fileName," read")
            suite[types[j]][string(degree,"v")] = @benchmarkable Performance.performanceSetVincent($dataSet) samples=100 seconds=20 setup=(println($fileName))
            suite[types[j]][string(degree,"s")] = @benchmarkable Performance.performanceSetSturm($dataSet) samples=100 seconds=20 setup=(println($fileName))
        end
    end

    results = run(suite)
    BenchmarkTools.save("res2.json",results)
end
 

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

 
function benchmarkSetGroup()
    dict = DataSet.readJSONData("ds.json")
    types = ["int", "rat", "irr", "coe", "mig"]
    
    suite = BenchmarkGroup()
    #bitSize = 100
    degree = 20
    bs = [80,85,90,95,100,105,110,115,120,125,130]
    for type in types
        suite[type]= BenchmarkGroup()
        for bitSize in bs
            cluster = "$degree-$(bitSize)"
            categoryV = "$(cluster)v"
            suite[type][categoryV] = @benchmarkable performanceSet($dict, $type, $cluster, IntervalModule.vincentSolver) samples=10 seconds=10 setup=(println($categoryV))
            categoryS =  "$(cluster)s"
            suite[type][categoryS] = @benchmarkable performanceSet($dict, $type, $cluster, IntervalModule.sturmSolver) samples=10 seconds=10 setup=(println($categoryS))
        end
    end
    results = run(suite)
    BenchmarkTools.save("d(20)bs(80-130).json",results)
end

end

#Performance.createSetGroup()
#Performance.benchmarkSetGroup()