# h sabri, the RootIsolation branch of alcyon-lab (https://gitlab.com/alcyon-lab/alcyon.jl, branch
# RootIsolation), benchmark/reports/Reports.jl.
using Polynomials
using Oscar
using StringBuilders
using JSON
using BenchmarkTools



include("../../../../../../data/alcyon-lab-RootIsolation/generators/DataSet.jl")
include("../../FileUtility.jl")
import alcyon; const VincentModule = alcyon.Algebra.Polynomials.RootIsolation.VincentModule  # consolidation step 2: was include("../../src/Vincent/Vincent.jl")
import alcyon; const SturmModule = alcyon.Algebra.Polynomials.RootIsolation.SturmModule  # consolidation step 2: was include("../../src/Sturm/Sturm.jl")
import alcyon; const PolynomialUtility = alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility  # consolidation step 2: was include("../../src/PolynomialUtility/PolynomialUtility.jl")


isRational = (oscarRoot) -> occursin(r"of\s*\d+x\s*[-+]", string(oscarRoot))
isIrrational = (oscarRoot) -> occursin(r"of\s*\d*x\^\d+", string(oscarRoot))
isInteger = (oscarRoot) -> occursin(r"of\s*x\s*[-+]", string(oscarRoot))


function sampleOutputScreen(cfs)
    R, x = PolynomialRing(QQ, "x")
    polynom = Polynomial(cfs)
    println("\n\tPolynom:")
    println("$polynom\n")
    oscarPoly = R(cfs)
    realRoots = filter(r -> isreal(r), Oscar.roots(oscarPoly, QQBar))

    println("\tOscar:")
    for ri in realRoots
        println("$ri")
    end

    println("\n\tVincent:")
    intervalVincent = vincentSolver(polynom)
    println("$(replace(string(intervalVincent),"Vector{Number}"=>""))\n")


    println("\tSturm:")
    intervalSturm = sturmSolver(polynom)
    println("$(replace(string(intervalSturm),"Vector{Number}"=>""))\n")

end



function writeLog(textToLog, logFile="reports/log.txt")
    rd = FileUtility.readFromFile(logFile)
    FileUtility.writeToFile(logFile, "$rd$textToLog")
end

function getsetName(types, degs, bss, solvers, toindex)
    return "[$(join(types,"-"))]d[$(join(degs,"-"))]b[$(join(bss,"-"))]s[$(join( solvers,"-"))][$toindex]"
end

function rootReport(sourceFile, types, degs, bss, toindex)
    setName = getsetName(types, degs, bss, [], toindex)
    println("Root report set of polynomials $setName")
    writeLog("\n$setName")
    tstart = time()
    dict = DataSet.readJSONData(sourceFile)
    intCount = 0
    ratCount = 0
    irrCount = 0
    polynomCount = 0
    degreCount = 0
    multipleRoots = 0
    zeroRoot = 0
    R, x = PolynomialRing(QQ, "x")
    iCount = Dict()
    dCount = Dict()

    for type in types
        for degree in degs
            for bitSize in bss
                cluster = "$degree-$(bitSize)"
                #println(cluster)
                cls = DataSet.getCluster(dict, type, cluster)

                ic1 = 0
                dc1 = 0

                if (length(cls) > 1)
                    for ii = 1:toindex
                        coefs = DataSet.parsePolynomial(cls[ii])


                        oscarPoly = R(coefs)
                        rootsAll = Oscar.roots(oscarPoly, QQBar)
                        oscarRealRoots = filter(r -> isreal(r), rootsAll)

                        countofInt = length(filter(item -> isInteger(item), oscarRealRoots))
                        intCount = intCount + countofInt
                        countofRat = length(filter(item -> isRational(item), oscarRealRoots))
                        ratCount = ratCount + countofRat
                        countofIrr = length(filter(item -> isIrrational(item), oscarRealRoots))
                        irrCount = irrCount + countofIrr
                        polynomCount = polynomCount + 1
                        degreCount = degreCount + (length(coefs) - 1)

                        ic1 = ic1 + countofIrr + countofInt + countofRat
                        dc1 = dc1 + (length(coefs) - 1)

                        polynom = Polynomial(coefs)
                        if (!PolynomialUtility.isSquareFree(polynom))
                            println("multiple root: $degree-$bitSize $ii")
                            multipleRoots = multipleRoots + 1
                        end
                        if (coefs[1] == 0)
                            println("zero root: $degree-$bitSize $ii")
                            zeroRoot = zeroRoot + 1
                        end
                    end
                end
                iCount[cluster] = ic1
                dCount[cluster] = dc1
            end
        end
    end
    res = "int Count: $intCount\n"
    res = "$(res)rat Count: $ratCount\n"
    res = "$(res)irr Count: $irrCount\n"
    res = "$(res)complex Count: $(degreCount-intCount-ratCount-irrCount)\n"
    res = "$(res)polynom Count: $polynomCount\n"
    res = "$(res)degree Count: $degreCount\n"
    res = "$(res)multiple root Count: $multipleRoots\n"
    res = "$(res)zero root Count: $zeroRoot\n"
    println(res)
    writeLog("\ttime: $(time()-tstart) \n$res")

    println(setName)
    println("Total real roots:")
    println("\t\t", join(map(i -> string(i), bss), "\t"))
    for degree in degs
        print("$degree\t\t")
        for bitSize in bss
            cluster = "$degree-$(bitSize)"
            if (cluster in keys(iCount))
                print(iCount[cluster], "\t")
            end
        end
        print("\n")
    end
    println("Total degree:")
    for degree in degs
        print("$degree\t\t")
        for bitSize in bss
            cluster = "$degree-$(bitSize)"
            if (cluster in keys(dCount))
                print(dCount[cluster], "\t")
            end
        end
        print("\n")
    end

end

function summaryDataset(file)
    dict = DataSet.readJSONData(file)
    ts = ["int", "rat", "irr", "coe", "mig", "mix"]
    ds = [10, 12, 15, 20, 30]
    bs = [50, 70, 100, 150, 200]
    mrg = join(map(i -> string(i), bs), "\t")
    for ti in ts
        println("$ti \t\t $mrg ")
        println("------------------------------------------------------------------")
        for di in ds
            print("$di\t\t")
            for bi in bs
                cluster = "$di-$bi"
                ri = get(dict[ti], cluster, [])
                cnt = min(100, length(ri))
                print("$cnt\t")
            end
            print("\n")
        end
        print("\n")
    end
end

pars = Dict(
    "type" => ["int", "rat", "irr", "coe", "mig", "mix"],
    "deg" => [10, 12, 15, 20, 30],
    "bs" => [50, 70, 100, 150, 200],
    "alg" => ["v", "s", "o"],
    "count" => 150
)

function benchmarkReport(filename)
    res = BenchmarkTools.load(filename)
    println("reading benchmark file: $filename")
    suite = res[1]
    for ti in pars["type"]
        if (ti in keys(suite))
            println(ti)
            for di in pars["deg"]
                for bi in pars["bs"]
                    for ai in pars["alg"]
                        bmi = "$di-$bi$ai"
                        if (bmi in keys(suite[ti]))
                            println("\t$bmi\t$(suite[ti][bmi])")
                        end
                    end
                end
            end
        end
    end
end



#sampleOutputScreen(DataSet.getPolynomialCoefficients(DataSet.readJSONData("results/ds/ds.json"), "int", "10-100", 5))
#rootReport("results/ds/ds.json", ["int"], [10, 12, 15, 20, 30], [50, 70, 100, 150, 200], 100)
#rootReport("results/ds/ds.json", ["mix"], [10], [50, 70, 100, 150, 200], 100)
#summaryDataset("results/ds/ds.json")
#benchmarkReport("results/bm/Deneme-t[int]d[10-12]b[50]s[v-s][100][5-20].json")