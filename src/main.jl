using Polynomials
using Oscar
using BenchmarkTools

#include("PerformanceTest/PerfromanceTest.jl")
include("PolynomialUtility/PolynomialUtility.jl")
include("IntervalCheck/OscarIntervalCheck.jl")
include("Vincent/Vincent.jl")
include("DataSet/DataSet.jl")
#include("File/FileUtility.jl")
include("IntervalCheck/IntervalCheck.jl")
#include("PerformanceTest/PerfromanceTest.jl")


function benchmarkTest()
    R, x = PolynomialRing(QQ, "x") 
    dict = DataSet.readJSONData("ds.json")
    tt = ["int", "rat", "irr", "coe", "mig"]    
    bitSize = 100
    degree = 20
    index = 2
    for typ in tt     
        println(typ)   
        cfs = DataSet.getPolynomialCoefficients(dict,typ,"$degree-$bitSize",index)
        polynom = Polynomial(cfs)
        #println(polynom)
        oscarPoly = R(cfs)     
        #boscar= @btime  Oscar.roots( $oscarPoly, $QQBar) 
        bVincent= @btime IntervalModule.vincentSolver($polynom) 
        bSturm= @btime IntervalModule.sturmSolver($polynom) 
    end
    
end

function correctcheck()
    R, x = PolynomialRing(QQ, "x") 
    dict = DataSet.readJSONData("ds.json")
    tt = ["int", "rat", "irr", "coe", "mig"]    
    bitSize = 100
    degree = 20
    index = 2
    for typ in tt     
        println(typ)   
        cfs = DataSet.getPolynomialCoefficients(dict,typ,"$degree-$bitSize",index)
        polynom = Polynomial(cfs)
        println(polynom)
        oscarPoly = R(cfs)
        roots =  Oscar.roots( oscarPoly, QQBar)
        for r in roots
            isreal(r) && println(  SubString(string(r),1,18)  )
        end
        intervalVincent= IntervalModule.vincentSolver(polynom)          
        println(intervalVincent)          
        if(!OscarInterval.checkRootsCorrect(polynom, roots, intervalVincent))
            println("Vincent intervals not correct")
            return
        else
            println("correct")
        end
    end
end


benchmarkTest()
#correctcheck()

