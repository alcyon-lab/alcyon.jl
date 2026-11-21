# h sabri, the RootIsolation branch of alcyon-lab (https://gitlab.com/alcyon-lab/alcyon.jl, branch
# RootIsolation), benchmark/Performance.jl.

using BenchmarkTools
using Polynomials
using Oscar
using JSON

import alcyon; const VincentModule = alcyon.Algebra.Polynomials.RootIsolation.VincentModule  # consolidation step 2: was include("../src/Vincent/Vincent.jl")
import alcyon; const SturmModule = alcyon.Algebra.Polynomials.RootIsolation.SturmModule  # consolidation step 2: was include("../src/Sturm/Sturm.jl")
include("../../../../../data/alcyon-lab-RootIsolation/generators/DataSet.jl")
include("../FileUtility.jl")
import alcyon; const PolynomialUtility = alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility  # consolidation step 2: was include("../src/PolynomialUtility/PolynomialUtility.jl")

R, x = PolynomialRing(QQ, "x")
vincentSolver = (cfs) -> VincentModule.Vincent(Polynomial(cfs))
sturmSolver = (cfs) -> SturmModule.Sturm(Polynomial(cfs))
sturmOnlySeqSolver = (cfs) -> SturmModule.SturmOnlySequence(Polynomial(cfs))
oscarSolver = (cfs) -> Oscar.roots(R(cfs), QQBar)

solverDict = Dict("v" => vincentSolver, "s" => sturmSolver, "o" => oscarSolver, "s2" => sturmOnlySeqSolver)


function performanceSet(cls, solver::Function, toindex, toInt::Function)
    for index = 1:toindex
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
    return "bm/$prefix-t[$(join( types,"-"))]d[$(join( degs,"-"))]b[$(join(bss,"-"))]s[$(join( solvers,"-"))][$toindex][$samp-$sec].json"
end

function writeLog(textToLog)
    logFile = "bm/log.txt"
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
    dict = DataSet.readJSONData(joinpath(DataSet.DATADIR, "ds", "ds.json"))
    prefix = "sturm_compare"
    benchmarkSetGroup(dict, prefix, types, degs, bss, solvers, toindex, samp, sec, x -> x)
end
"""
Rational and integer coefficient comparison
"""
function benchMarkToIntegerCoefficient()
    dict = DataSet.readJSONData(joinpath(DataSet.DATADIR, "ds", "ds.json"))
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


#benchmarkSetGroup(DataSet.readJSONData("results/ds/ds.json"), "Deneme", ["int"], [10, 12], [50], ["v", "s"], 100, 5, 20, x -> x)