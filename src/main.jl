using Polynomials
using Oscar
using BenchmarkTools

#include("PerformanceTest/PerfromanceTest.jl")
include("PolynomialUtility/PolynomialUtility.jl")
#include("IntervalCheck/OscarIntervalCheck.jl")
include("Vincent/Vincent.jl")
include("../benchmark/DataSet.jl")
#include("DataSet/DataSet.jl")
#include("File/FileUtility.jl")
#include("IntervalCheck/IntervalCheck.jl")
#include("PerformanceTest/PerfromanceTest.jl")

function create_TestCasesPUBPLB()
    R, x = PolynomialRing(QQ, "x") 
    dict = DataSet.readJSONData("ds.json")
    for i=1: 1
    cfs = DataSet.getPolynomialCoefficients(dict,"int","16-120",i*1)
    #cfs = [-1308745812249250334835885360786540, -1342663161529337396776131255150, 286880807647158264692840723510, 1513295636636079426566125913446, 109288520748427169704271954810, 558833044316897201470543129891, 549582511451083598973791795, -247121174728126354692055465, -646557838514152997932367536, -46657238493166314212484920, 94485889586835201657399, 10233553003302580061265, 53214398019097389390915, 54059878139714546279, -11664627402342484055, -11982074132697551, 604562446389790, 623640018140, 196529911, 24065, 1]
    stringCoeff = "[$(join(map( r -> ((denominator(r)==1) ? string(numerator(r)) : string(r))  ,cfs),", "))]"
    oscarPoly = R(cfs)
    rts = Oscar.roots(oscarPoly, QQBar)
    realRoots = filter( i -> isreal(i), rts)
    
    RegexQQBarRoot=r"(?<=Root\s)[+-]?\d+\..+(?=\sof)"
    floatRoots = map( i->  parse(Float64, match(RegexQQBarRoot ,string(i)).match), realRoots)
    positiveRoots = filter(i -> (i>0), floatRoots)
    println("floatRoots: $floatRoots")
    minAbs = positiveRoots[1]
    maxAbs = positiveRoots[1]
    for (i, fi) in enumerate(positiveRoots)
        fi< minAbs && (minAbs = fi)
        fi>maxAbs && (maxAbs = fi)
        #println(realRoots[i])
        #println("inner min max: $minAbs * $maxAbs")
    end
    println("min max: $minAbs * $maxAbs")
    polynom = Polynomial(cfs)
    println("PLB: $(PolynomialUtility.PLB(polynom))")
    println("PUB: $(PolynomialUtility.PUB(polynom))")
    println(PolynomialUtility.PUB(polynom))
    #= s1 = "@test PolynomialUtility.PUB(Polynomials.Polynomial{Rational{BigInt}}($(stringCoeff)))>$(maxAbs)"
    s2 = "@test PolynomialUtility.PLB(Polynomials.Polynomial{Rational{BigInt}}($(stringCoeff)))<$(minAbs)"
    println("$(s1)\n$(s2)") =#
    end
    
    
end
function readBenchmark(filename)
    res = BenchmarkTools.load(filename)
    return res[1]
end
function table(filename, types, degreeMin, degreeMax, bs, algs, eval:: Function=i->time(median(i)))
    suit = readBenchmark(filename)
    for type in types
        v=[]
        for degree = degreeMin: degreeMax            
            for alg in algs
                push!(v, eval(suit[type]["$degree-$bs$alg"]))
            end
        end
        println("type:$type $v")
    end

end
function testIrr()
    R, x = PolynomialRing(QQ, "x")     
    oscarPoly = R([-23,0,0,0,0,1])
    println(oscarPoly)
    rootsAll =  Oscar.roots( oscarPoly, QQBar)
    for ri in rootsAll
        println(ri)
    end
end
function testOscar()
    R, x = PolynomialRing(QQ, "x")
    p = R([-2,0,0,1])
    rts = Oscar.roots(p,QQBar)
    for r in rts
        println(r)
    end
end

function tx()

    benchmarkTask = @task begin
        println("benchmark process started")
        dict = DataSet.readJSONData("ds3.json")
        performanceSet(dict, "int", "100-100", vincentSolver, 100)
        println("benchmark process finished")
    end
    t = @task begin
        schedule(benchmarkTask)
        sleep(1)
        if(istaskdone(benchmarkTask))
            println("in time")
        else
            println("not in time")
        end
    end
    schedule(t)
    wait(t)
end
tx()


