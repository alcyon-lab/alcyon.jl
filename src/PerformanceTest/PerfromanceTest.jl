module Performance
using BenchmarkTools
using Polynomials
using BenchmarkTools

include("../IntervalCheck/IntervalCheck.jl")
include("../Vincent/Vincent.jl")
include("../Sturm/Sturm.jl")
include("../DataSet/DataSet.jl")
include("../File/FileUtility.jl")


function performanceSet(set, solver:: Function)
    for i= 1:lastindex(set.list)
        performanceSinglePolynomial(set.list[i].polynom, solver)
    end
end

function performanceSinglePolynomial(polynom:: Polynomial, solver:: Function)
        intervals = solver(polynom)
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
    setData =  DataSet.getSet(count, degree, numBound, denBound, indexBound)
    FileUtility.writeToFile(fileName , setData.sSet) 
    return fileName      
end

function performanceFile(fileName)
    dataSet = fileToSet(fileName)
    println("Vincet:")
    @time performanceSet(dataSet, IntervalModule.vincentSolver)    
    println("Sturm:")
    @time performanceSet(dataSet, IntervalModule.sturmSolver)
    isVincentCorrect = checkSetCorrect(dataSet, IntervalModule.vincentSolver)
    isSturmCorrect = checkSetCorrect(dataSet, IntervalModule.sturmSolver)
    return isVincentCorrect && isSturmCorrect
end

function setGroup()   
    types = ["int","rat","irr"] 
    for j = 1: lastindex(types)
        for degree = 10:20
            count = 10
            println("$(types[j]) degree: $degree")
            numBound = 10
            denBound =  (j==1) ?  1 : numBound
            indexBound = (j<3) ?  1 : 5
            fileName = generateAndSaveDataSet(count,degree, numBound, denBound, indexBound, types[j])
            println(fileName)
            isCorrect = performanceFile(fileName)
            if(!isCorrect)
                println("INCORRECT") 
                return
            end
        end
    end

end

#bv, bs = comp()

#@time performanceSinglePolynomial(polynom,vincentSolver)
#@time performanceSinglePolynomial(polynom,vincentSolver)
#@time performanceSinglePolynomial(polynom,vincentSolver)
#b= @benchmark performanceSinglePolynomial(polynom,vincentSolver)


#println("VINCENT")
#@benchmark performanceSet(set, vincentSolver)


#println("STURM")
#@benchmark performanceSet(set, sturmSolver)
end

Performance.setGroup()
#Performance.performanceFile("src/DataSet/data/s_100_10_10_5.txt")