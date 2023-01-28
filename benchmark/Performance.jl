
using BenchmarkTools
using Polynomials
using Oscar
using JSON

include("../src/Vincent/Vincent.jl")
include("../src/Sturm/Sturm.jl")
include("DataSet.jl")
include("FileUtility.jl")
include("../src/PolynomialUtility/PolynomialUtility.jl")

R, x = PolynomialRing(QQ, "x") 
vincentSolver = (cfs) ->  VincentModule.Vincent(Polynomial(cfs))
sturmSolver = (cfs) -> SturmModule.Sturm(Polynomial(cfs))
oscarSolver = (cfs) -> Oscar.roots(R(cfs),QQBar)


 function performanceSet(cls, solver:: Function, toindex)
    for index= 1:toindex
        coefs = DataSet.parsePolynomial(cls[index])
        #println(coefs)
        #polynom = Polynomial(coefs)
        performanceSinglePolynomial(coefs, solver)
        
    end
end

function performanceSinglePolynomial(cfs, solver:: Function)
        intervals = solver(cfs)
end
 


function bencmarkSingle(sourceFile, type, degree, bitSize, index)
    dict = DataSet.readJSONData(sourceFile)  
    suite = BenchmarkGroup()
    samp = 10
    sec = 10
    cluster = "$degree-$(bitSize)"
    cfs = DataSet.getPolynomialCoefficients(dict, type, cluster, index)
    polynom = Polynomial(cfs)

    R, x = PolynomialRing(QQ, "x") 
    oscarPoly = R(cfs)
    
    suite["v"] = @benchmarkable performanceSinglePolynomial($polynom, vincentSolver) samples=samp seconds=sec 
    suite["s"] = @benchmarkable performanceSinglePolynomial($polynom, sturmSolver) samples=samp seconds=sec 
    suite["o"] = @benchmarkable Oscar.roots( $oscarPoly, QQBar) samples=samp seconds=samp 
    results = run(suite)
    outputFile = "t($type)d($degree)bs($bitSize)i($index)"
    BenchmarkTools.save("$outputFile.json",results)

    println("$outputFile \n $results")
end

function benchMarkToIntegerCoefficient(sourceFile, type, degree, bitSize, index)
    dict = DataSet.readJSONData(sourceFile)  
    suite = BenchmarkGroup()
    samp = 5
    sec = 5
    cluster = "$degree-$(bitSize)"
    cfs = DataSet.getPolynomialCoefficients(dict, type, cluster, index)
    polynom = Polynomial(cfs)

    R, x = PolynomialRing(QQ, "x") 
    oscarPoly = R(cfs)
    
    suite["v"] = @benchmarkable performanceSinglePolynomial($polynom, vincentSolver) samples=samp seconds=sec 
    suite["s"] = @benchmarkable performanceSinglePolynomial($polynom, sturmSolver) samples=samp seconds=sec 
    suite["o"] = @benchmarkable Oscar.roots( $oscarPoly, QQBar) samples=samp seconds=samp 

    cfsI = PolynomialUtility.toIntegerCoefficients(cfs)
    polynomI = Polynomial(cfsI)
    oscarPolyI = R(cfsI)

    suite["vi"] = @benchmarkable performanceSinglePolynomial($polynomI, vincentSolver) samples=samp seconds=sec 
    suite["si"] = @benchmarkable performanceSinglePolynomial($polynomI, sturmSolver) samples=samp seconds=sec 
    suite["oi"] = @benchmarkable Oscar.roots( $oscarPolyI, QQBar) samples=samp seconds=samp 

    results = run(suite)
    outputFile = "RI_t($type)d($degree)bs($bitSize)i($index)"
    BenchmarkTools.save("$outputFile.json",results)

    println("$outputFile \n $results")
    
end

#benchmarkSetGroup("ds.json", ["mig"], 20,1,20,  120,1,120)
function  tt()
    dict = DataSet.readJSONData("ds.json")
    println("int ",DataSet.getPolynomialCoefficients(dict,"int","10-100",1))
    println("rat ",DataSet.getPolynomialCoefficients(dict,"rat","10-100",1))
    println("irr ",DataSet.getPolynomialCoefficients(dict,"irr","10-100",1))
    println("coe ",DataSet.getPolynomialCoefficients(dict,"coe","10-100",1))
    println("mig ",DataSet.getPolynomialCoefficients(dict,"mig","10-100",1))
end

function benchmarkSetGroup(sourceFile, polyTypes, degs, bss, solvers, toindex, samp, sec)
    fname = getJsonFileName(polyTypes,degs,bss,solvers,toindex,samp,sec)
    println("Benchmark test for set of polynomials $fname")
    writeLog("\n$fname\tsolving")
    dict = DataSet.readJSONData(sourceFile)  
    suite = BenchmarkGroup()  
    found= 0
    notFound=0  
    for type in polyTypes
        suite[type]= BenchmarkGroup()
        for degree in degs
            for bitSize in bss
                cluster = "$degree-$(bitSize)"
                cls = DataSet.getCluster(dict,type,cluster)
                if(length(cls)>1)                    
                    for ai in solvers
                        found = found+1
                        category = "$cluster$ai"
                        solverFunction = solverDict[ai]
                        #println(solverFunction)
                        detailedDescription = "$type-$category"  
                        suite[type][category] = @benchmarkable performanceSet($cls, $solverFunction, $toindex) samples=samp seconds=sec setup=(println($detailedDescription)) 
                    end
                else
                    notFound =notFound+length(solvers)
               end
            end
        end
    end
    tstart= time()
    results = run(suite, verbose = true, seconds = 10) 
    elapsedTime =time()-tstart
    detail = "($(found) of $(found+notFound))\ttime: $elapsedTime"
    success = (found!=0)
    if (!success)
         detail ="$detail empty"
    else
       detail = "$detail $((notFound==0) ? "full" : "missing")"
       BenchmarkTools.save(fname,results) 
    end    
    println("elapsed time: $detail")        
    writeLog("\t$detail") 
    return  success
end

function readBenchmark(filename)    
    res = BenchmarkTools.load(filename)
    println("reading benchmark file: $filename")
    suite = res[1]
    #println(suite)
    for ti in vars["typ"]
        if(ti in keys(suite))
            println(ti)
            for di in vars["deg"]
                for bi in vars["bs"]                    
                    for ai in vars["alg"]
                        bmi = "$di-$bi$ai"
                        if(bmi in keys(suite[ti]))
                            println("\t$bmi")
                        end
                    end
                    
                end
            end
        end
    end
end

solverDict = Dict("v"=>vincentSolver, "s"=>sturmSolver, "o"=>oscarSolver)
function createEmpteSolveDictionary()    
    dicsolve = Dict()
    for type in vars["typ"]
        dtype = Dict()
        for degree in vars["deg"]
            for bitSize in vars["bs"]
                cluster = "$degree-$(bitSize)"
                vs =[]
                for algs in vars["alg"]
                    push!(vs, false)
                end
                dtype[cluster]=vs
            end
        end
        dicsolve[type] = dtype
    end
    println(dicsolve)
    FileUtility.writeToFile("solve3.json", JSON.json(dicsolve))
end
function summaryDataset()
    dict = DataSet.readJSONData("solve3.json")
    ts = ["int", "rat", "irr", "coe", "mig", "mix"]
    ds = [10, 15, 20, 30, 50, 100]
    bs = [50,70,100,150,200,500,1000]
    mrg =join(map(i->string(i),bs),"\t")
    for ti in ts
        println("$ti \t\t $mrg ")
        println("------------------------------------------------------------------")
        for di in ds
            print("$di\t\t")
            for bi in bs
                cluster = "$di-$bi"
                ri = get(dict[ti],cluster,[])
                for vi in ri
                    #print("$algs\t")
                    print(vi ? 1 : 0)
                end
                print("\t")
            end
            print("\n")
        end
        print("\n")
    end
end
function updateSolve(polyTypes, degs, bss)
    tString = join( polyTypes,"-")
    println("Updating solve t($tString)d($degs)bs($bss)")
    dict = DataSet.readJSONData("ds3.json")  
    dsolve = DataSet.readJSONData("solve3.json")
    tstart= time()
    for type in polyTypes
        for degree in degs
            for bitSize in bss
                cluster = "$degree-$bitSize"   
                r1 = performanceSet(dict, type, cluster, vincentSolver, 100)   
                dsolve[type][cluster][1]=true
                FileUtility.writeToFile("solve3.json", JSON.json(dsolve))
                println("$type-$cluster-v")

                # r2 = performanceSet(dict, type, cluster, sturmSolver, 100)
                # dsolve[type][cluster][2]=true
                # FileUtility.writeToFile("solve3.json", JSON.json(dsolve))
                # println("$type-$cluster-s")

                r3 = performanceSet(dict, type, cluster, oscarSolver, 100)
                dsolve[type][cluster][3]=true
                FileUtility.writeToFile("solve3.json", JSON.json(dsolve))
                println("$type-$cluster-o")
            end
        end
    end    
    
    println("elapsed time: $(time()-tstart)") 
    
    summaryDataset()
end
function getJsonFileName(types,degs,bss,solvers,toindex,samp,sec)
    return "bm/t[$(join( types,"-"))]d[$(join( degs,"-"))]b[$(join(bss,"-"))]s[$(join( solvers,"-"))][$toindex][$samp-$sec].json"
end
function writeLog(textToLog)
    logFile ="bm/log.txt"
    rd = FileUtility.readFromFile(logFile)
    FileUtility.writeToFile(logFile,"$rd$textToLog")
end
function t5()
    types = ["int"]
    degs = [30] 
    bss = [50]
    solvers = ["v","o","s"]
    toindex = 100
    samp = 5
    sec = 10
    for ti in types
        for bi in bss
            if(benchmarkSetGroup("ds4/ds5.json", [ti], degs, [bi], solvers, toindex,samp,sec))
                readBenchmark(getJsonFileName([ti], degs, [bi], solvers, toindex,samp,sec))
            end
        end
    end
end
function t6()
#=     pars = Dict(
        "type"=> ["int", "rat", "irr", "coe", "mig", "mix"],
        "deg"=>[10, 12, 15, 20, 30],
        "bs"=>[50,70,100,150,200],
        "alg"=>["v","s","o"],
        "count"=>150
        ) =#
    #30-200 9:12-9:30
    #30-150 9:30-9:43
    #20-200 9:57-10:09
    types = ["mig"] 
    degs = [10]#[10, 12, 15, 20, 30] 
    bss =  [200]#[50, 70, 100,150,200]
    solvers = ["o"]#,"s","o"]
    toindex = 100
    samp = 5
    sec = 20
    for ti in types
        tsingle= [ti]
        if(benchmarkSetGroup("ds4/ds5.json",tsingle, degs, bss, solvers, toindex,samp,sec))
            readBenchmark(getJsonFileName(tsingle, degs, bss, solvers, toindex,samp,sec))
        end
    end
end
t6()
# f1 = "ds3-t(int)d([10])bs([50])(1).json"
# f2 = "ds3-t(int)d([10])bs([500])(1).json"
# readBenchmark(f1)
# readBenchmark(f2)
#mergeBenchmarks()


#nn= time()
#summaryDataset()
#updateSolve(["int"], [10,15,20,30,50,100], [1000])
#println("elapse time(s) $(time()-nn)")

#benchmarkSetGroup("ds3.json", ["int"], [20] ,  [100], 10)
#[10,15,20,30,50,100]
#tt()
#benchMarkToIntegerCoefficient("ds.json","rat",20,130,1)
#nn= time()

#tt()
#bencmarkSingle("ds.json", "int", 10, 100, 1)
#benchmarkSetGroup("ds.json", ["int"], 10,1,10,  100,1,100)

#println("elapse time(s) $(time()-nn)")

