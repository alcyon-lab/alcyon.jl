# h sabri, the RootIsolation branch of alcyon-lab (https://gitlab.com/alcyon-lab/alcyon.jl, branch
# RootIsolation), benchmark/correctness/Correctness.jl.

using Polynomials
using Oscar
using StringBuilders
using JSON


include("../../correctness/OscarIntervalCheck.jl")
include("../../../../../../data/alcyon-lab-RootIsolation/generators/DataSet.jl")
include("../../FileUtility.jl")
import alcyon; const VincentModule = alcyon.Algebra.Polynomials.RootIsolation.VincentModule  # consolidation step 2: was include("../../src/Vincent/Vincent.jl")
import alcyon; const SturmModule = alcyon.Algebra.Polynomials.RootIsolation.SturmModule  # consolidation step 2: was include("../../src/Sturm/Sturm.jl")
import alcyon; const PolynomialUtility = alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility  # consolidation step 2: was include("../../src/PolynomialUtility/PolynomialUtility.jl")

vincentSolver = (polynom) -> VincentModule.Vincent(polynom)
sturmSolver = (polynom) -> SturmModule.Sturm(polynom)

function checkCorrectness(sourceFile, polyTypes, degrees, bss, indexMin=1, indexMax=100)
    sb = StringBuilder()
    [append!(sb, String(it)) for it in polyTypes]
    println("Checking correctness of set of polynomials :t($(String(sb)))d($degrees)bs($bss)i($indexMax)")
    R, x = PolynomialRing(QQ, "x")
    dict = DataSet.readJSONData(sourceFile)
    for type in polyTypes
        for degree in degrees
            for bitSize in bss
                cluster = "$degree-$bitSize"
                for index = indexMin:indexMax
                    println("$type $cluster $index")
                    cfs = DataSet.getPolynomialCoefficients(dict, type, cluster, index)
                    polynom = Polynomial(cfs)
                    tstart = time()
                    print("\t Oscar")
                    oscarPoly = R(cfs)
                    rootsAll = Oscar.roots(oscarPoly, QQBar)
                    realRoots = filter(r -> isreal(r), rootsAll)

                    println("\t finished $(time()-tstart)")

                    tstart = time()
                    print("\t Sturm")
                    intervalSturm = sturmSolver(polynom)

                    if (!OscarInterval.checkRootsCorrect(polynom, realRoots, intervalSturm))
                        println(polynom)
                        println("$(type)-$(cluster)-$index")
                        println("Sturm intervals not correct")
                        return
                    end
                    println("\t finished $(time()-tstart)")

                    tstart = time()
                    print("\t Vincent")
                    intervalVincent = vincentSolver(polynom)

                    if (!OscarInterval.checkRootsCorrect(polynom, realRoots, intervalVincent))
                        println(polynom)
                        println("$(type)-$(cluster)-$index")
                        println("Vincent intervals not correct")
                        return
                    end
                    println("\t finished $(time()-tstart)")
                end

            end
        end
    end
    println("Interval correct")
end


checkCorrectness(joinpath(DataSet.DATADIR, "ds", "ds.json"), ["int"], [10, 20], [100], 5, 5)
















