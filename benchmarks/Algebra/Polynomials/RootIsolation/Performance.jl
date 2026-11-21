# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation),
# julia/benchmark/Performance.jl.

using BenchmarkTools
using Polynomials
using Oscar
using JSON

import alcyon; const VincentModule = alcyon.Algebra.Polynomials.RootIsolation.VincentModule  # consolidation step 2: was include("../src/Vincent/Vincent.jl")
import alcyon; const SturmModule = alcyon.Algebra.Polynomials.RootIsolation.SturmModule  # consolidation step 2: was include("../src/Sturm/Sturm.jl")
include("../../../../data/rootisolation/generators/DataSet.jl")
include("FileUtility.jl")
import alcyon; const PolynomialUtility = alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility  # consolidation step 2: was include("../src/PolynomialUtility/PolynomialUtility.jl")


R, x = PolynomialRing(ZZ, "x")

vincentSolver = (cfs) -> VincentModule.Vincent(Polynomial(cfs))
sturmSolver = (cfs) -> SturmModule.Sturm(Polynomial(cfs))
sturmOnlySeqSolver = (cfs) -> SturmModule.SturmOnlySequence(Polynomial(cfs))
oscarSolver = (cfs) -> Oscar.roots(R(cfs), CalciumQQBar)

solverDict = Dict("v" => vincentSolver, "s" => sturmSolver, "o" => oscarSolver, "s2" => sturmOnlySeqSolver)


function performanceSet(cls, solver::Function, toindex, toInt::Function)
    lim = min(toindex, length(cls))
    for index = 1:lim
        cfs = DataSet.parsePolynomial(cls[index])
        cfs2 = toInt(cfs)
        performanceSinglePolynomial(cfs2, solver)
    end
end

function performanceSinglePolynomial(cfs, solver::Function)
    intervals = solver(cfs)
end



function benchmarkSetGroup(dict, writeFilePrefix, polyTypes, degs, bss, solvers, toindex, samp, sec, toMonic)
    fname = getJsonFileName(writeFilePrefix, polyTypes, degs, bss, solvers, toindex, samp, sec)
    println("Benchmark test for set of polynomials $fname")
    writeLog("\n$fname\tsolving")
    suite = BenchmarkGroup()
    found = 0
    notFound = 0
    for type in polyTypes
        suite[type] = BenchmarkGroup()
        for degree in degs
            for bitSize in bss
                cluster = "$degree-$(bitSize)"
                cls = DataSet.getCluster(dict, type, cluster)
                if (length(cls) > 1)
                    for ai in solvers
                        found = found + 1
                        category = "$cluster$ai"
                        solverFunction = solverDict[ai]
                        detailedDescription = "$type-$category"
                        suite[type][category] = @benchmarkable performanceSet($cls, $solverFunction, $toindex, $toMonic) samples = samp seconds = sec setup = (println($detailedDescription))
                    end
                else
                    notFound = notFound + length(solvers)
                end
            end
        end
    end
    tstart = time()
    results = run(suite, verbose=true, seconds=10)
    elapsedTime = time() - tstart
    detail = "($(found) of $(found+notFound))\ttime: $elapsedTime"
    success = (found != 0)
    if (!success)
        detail = "$detail empty"
    else
        detail = "$detail $((notFound==0) ? "full" : "missing")"
        BenchmarkTools.save(fname, results)
    end
    println("elapsed time: $detail")
    writeLog("\t$detail")
    return success
end

function getJsonFileName(prefix, types, degs, bss, solvers, toindex, samp, sec)
    return "benchmark/$prefix-t[$(join( types,"-"))]d[$(join( degs,"-"))]b[$(join(bss,"-"))]s[$(join( solvers,"-"))][$toindex][$samp-$sec].json"
end

function writeLog(textToLog)
    logFile = "benchmark/log.txt"
    rd = FileUtility.readFromFile(logFile)
    FileUtility.writeToFile(logFile, "$rd$textToLog")
end

"""
Sturm and Sturm sequence comparison
"""
function SturmCompare()
    samp = 5
    sec = 20
    types = ["mix"]
    degs = [12, 15, 20]#[10, 12, 15, 20, 30] 
    bss = [70, 100, 150]#[50, 70, 100,150,200]
    solvers = ["s", "s2"]
    toindex = 100
    dict = DataSet.readJSONData(joinpath(DataSet.DATADIR, "julia", "results", "ds", "ds.json"))
    prefix = "sturm_compare"
    benchmarkSetGroup(dict, prefix, types, degs, bss, solvers, toindex, samp, sec, x -> x)
end
"""
Rational and integer coefficient comparison
"""
function benchMarkToIntegerCoefficient()
    dict = DataSet.readJSONData(joinpath(DataSet.DATADIR, "julia", "results", "ds", "ds.json"))
    samp = 5
    sec = 20
    types = ["rat", "mix", "coe"]
    degrees = [12, 15, 20]
    bitSizes = [70, 100, 150]
    solvers = ["v", "s", "o"]
    toindex = 100

    noChange = x -> x
    benchmarkSetGroup(dict, "ratcoef", types, degrees, bitSizes, solvers, toindex, samp, sec, noChange)

    toInt = cfs -> PolynomialUtility.toIntegerCoefficients(cfs)
    benchmarkSetGroup(dict, "intcoef", types, degrees, bitSizes, solvers, toindex, samp, sec, toInt)

end


#benchmarkSetGroup(DataSet.readJSONData("ds50C.json"), "Deneme", ["int","irr","mig","coe"], [20,40,60,80,100], [50,100,150,200,250], ["o"], 30, 5, 20, x -> x)
#benchmarkSetGroup(DataSet.readJSONData("ds50C.json"), "DS", ["mig"], [20, 40, 60, 80, 100], [50, 100, 150, 200, 250], ["o"], 30, 5, 20, x -> x)

benchmarkSetGroup(DataSet.readJSONData(joinpath(DataSet.DATADIR, "dsBig.json")), "DSBig", ["coe"], [5, 10, 15, 20, 25], [1000, 2000, 3000, 4000, 5000], ["o"], 30, 5, 20, x -> x)

