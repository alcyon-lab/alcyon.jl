
using Polynomials
using Oscar

#include("../IntervalCheck/IntervalCheck.jl")
include("OscarIntervalCheck.jl")
include("DataSet.jl")
#include("FileUtility.jl")
include("../src/Vincent/Vincent.jl")
include("../src/Sturm/Sturm.jl")

vincentSolver = (polynom) ->  VincentModule.Vincent(polynom)
sturmSolver = (polynom) -> SturmModule.Sturm(polynom)

function checkCorrectness(sourceFile, polyTypes, degreeMin, degreeStep, degreeMax, bitSizeMin, bitSizeStep, bitSizeMax )
    R, x = PolynomialRing(QQ, "x") 
    dict = DataSet.readJSONData(sourceFile)
    for type in polyTypes
        for degree = degreeMin:degreeStep:degreeMax
            for bitSize = bitSizeMin:bitSizeStep:bitSizeMax
                cluster = "$degree-$(bitSize)"
                for index=1:100
                    cfs = DataSet.getPolynomialCoefficients(dict,type,cluster,index)
                    polynom = Polynomial(cfs)
                    oscarPoly = R(cfs)
                    rootsAll =  Oscar.roots( oscarPoly, QQBar)
                    realRoots = filter(r -> isreal(r), rootsAll )
   
                    intervalSturm = sturmSolver(polynom)            
                    if(!OscarInterval.checkRootsCorrect(polynom, realRoots, intervalSturm))
                        println(polynom)
                        println("$(type)-$(cluster)-$index")                        
                        println("Sturm intervals not correct")
                        return
                    end 
                    
                    intervalVincent = vincentSolver(polynom)
                    if(!OscarInterval.checkRootsCorrect(polynom, realRoots, intervalVincent))
                        println(polynom)
                        println("$(type)-$(cluster)-$index")  
                        println("Vincent intervals not correct")
                        return
                    end 
                end

            end
        end
    end
    println("Interval correct")
end

#checkCorrectness("ds.json", ["int","rat","irr","coe","mig"], 15,1,15,  100,1,100)