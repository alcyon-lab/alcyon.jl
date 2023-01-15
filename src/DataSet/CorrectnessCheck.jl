module Correctness
using Polynomials
using Oscar

include("../IntervalCheck/IntervalCheck.jl")
include("../IntervalCheck/OscarIntervalCheck.jl")
include("../Vincent/Vincent.jl")
include("../Sturm/Sturm.jl")
include("../DataSet/DataSet.jl")
include("../File/FileUtility.jl")

function checkCorrectness(sourceFile)

    R, x = PolynomialRing(QQ, "x") 
    dict = DataSet.readJSONData(sourceFile)
    
    isCorrect = true
    for degree= 10:20  
        println("deg:$degree")     
        for bitSize=100:100
            println("bitSize:$bitSize")
            for index=1:100
                cfs = DataSet.getPolynomialCoefficients(dict,"mig","$degree-$bitSize",index)
                polynom = Polynomial(cfs)
                oscarPoly = R(cfs)
                #println(cfs)
                roots =  Oscar.roots( oscarPoly, QQBar)
                for r in roots
                    #isreal(r) && println(r)
                end

                intervalSturm = IntervalModule.sturmSolver(polynom)            
                if(!OscarInterval.checkRootsCorrect(polynom, roots, intervalSturm))
                    println("Sturm intervals not correct")
                    return
                end 

                
                intervalVincent = IntervalModule.vincentSolver(polynom)
                if(!OscarInterval.checkRootsCorrect(polynom, roots, intervalVincent))
                    println("Vincent intervals not correct")
                    return
                end 
            end
                               
        end        
    end

    println("Interval correct")
end


end

Correctness.checkCorrectness("ds.json")

