
using Polynomials
using Oscar
using StringBuilders

#include("../IntervalCheck/IntervalCheck.jl")
include("OscarIntervalCheck.jl")
include("DataSet.jl")
include("FileUtility.jl")
include("../src/Vincent/Vincent.jl")
include("../src/Sturm/Sturm.jl")
include("../src/PolynomialUtility/PolynomialUtility.jl")

vincentSolver = (polynom) ->  VincentModule.Vincent(polynom)
sturmSolver = (polynom) -> SturmModule.Sturm(polynom)

function checkCorrectness(sourceFile, polyTypes, degreeMin, degreeStep, degreeMax, bitSizeMin, bitSizeStep, bitSizeMax, indexMax=100 )
    sb = StringBuilder()
    [append!(sb, String(it)) for it in polyTypes]
    println("Checking correctness of set of polynomials :t($(String(sb)))d($degreeMin-$degreeStep-$degreeMax)bs($bitSizeMin-$bitSizeStep-$bitSizeMax)i(1-100)")
    R, x = PolynomialRing(QQ, "x") 
    dict = DataSet.readJSONData(sourceFile)
    for type in polyTypes
        for degree = degreeMin:degreeStep:degreeMax
            for bitSize = bitSizeMin:bitSizeStep:bitSizeMax
                cluster = "$degree-$(bitSize)"
                for index=1:indexMax
                    println("$type $cluster $index")
                    cfs = DataSet.getPolynomialCoefficients(dict,type,cluster,index)
                    polynom = Polynomial(cfs)
                    #println("cfs: $cfs")
                    #println("polynom: $polynom")
                    tstart= time()
                    print("\t Oscar")
                    oscarPoly = R(cfs)
                    rootsAll =  Oscar.roots( oscarPoly, QQBar)
                    realRoots = filter(r -> isreal(r), rootsAll )
                    println("\t finished $(time()-tstart)")
                    tstart= time()
                    print("\t Sturm")
                    intervalSturm = sturmSolver(polynom)            
                    if(!OscarInterval.checkRootsCorrect(polynom, realRoots, intervalSturm))
                        println(polynom)
                        println("$(type)-$(cluster)-$index")                        
                        println("Sturm intervals not correct")
                        return
                    end 
                    println("\t finished $(time()-tstart)")
                    tstart= time()
                    print("\t Vincent")
                    intervalVincent = vincentSolver(polynom)
                    if(!OscarInterval.checkRootsCorrect(polynom, realRoots, intervalVincent))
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

function checkSingle(cfs)
    R, x = PolynomialRing(QQ, "x") 
    tstart= time()
    print("\t Oscar")
    oscarPoly = R(cfs)
    rootsAll =  Oscar.roots( oscarPoly, QQBar)
    realRoots = filter(r -> isreal(r), rootsAll )
    println("\t finished $(time()-tstart)")
    polynom = Polynomial(cfs)
    tstart= time()
    print("\t Sturm")    
    intervalSturm = sturmSolver(polynom)         
    if(!OscarInterval.checkRootsCorrect(polynom, realRoots, intervalSturm))
        println(polynom)
        println("$(type)-$(cluster)-$index")                        
        println("Sturm intervals not correct")
        return
    end 
    println("\t finished $(time()-tstart)")
    tstart= time()
    print("\t Vincent")
    intervalVincent = vincentSolver(polynom)
    if(!OscarInterval.checkRootsCorrect(polynom, realRoots, intervalVincent))
        println(polynom)
        println("$(type)-$(cluster)-$index")  
        println("Vincent intervals not correct")
        return
    end 
    println("\t finished $(time()-tstart)")
    println("Interval correct")
end


function cg()
    deg = 20 #20
    bs = 130 #130
    index=35  #20
    checkCorrectnessSingle("ds.json", "int", deg, bs, index)
    checkCorrectnessSingle("ds.json", "rat", deg, bs, index)
    checkCorrectnessSingle("ds.json", "irr", deg, bs, index)
    checkCorrectnessSingle("ds.json", "coe", deg, bs, index)
    checkCorrectnessSingle("ds.json", "mig", deg, bs, index)
    
end

function VincentDetail(sourceFile, degree, bitSize, _index)
    #println("Checking correctnes of polynomial :t($type)d($degree)bs($bitSize)i($index)")
    dict = DataSet.readJSONData(sourceFile)  
    cluster = "$degree-$(bitSize)"
    for tp in ["int", "rat", "irr", "coe", "mig"]
        for index =1:_index
        cfs = DataSet.getPolynomialCoefficients(dict, tp, cluster, index)
        polynom = Polynomial(cfs)
        intervalVincent, det, summary = VincentModule._VincentDetailed(polynom)
        #println("$cluster\n$det")
        FileUtility.writeToFile("detailed/VincDet-$tp-$cluster-$index.txt",det)
        println("$tp-$cluster-$index : $summary")
        end
        println("")
    end
end

function sturmDetail(sourceFile, degree, bitSize, _index)
    dict = DataSet.readJSONData(sourceFile)  
    cluster = "$degree-$(bitSize)"
    for tp in ["int", "rat", "irr", "coe", "mig"]
        for index =1:_index
            cfs = DataSet.getPolynomialCoefficients(dict, tp, cluster, index)
            polynom = Polynomial(cfs)
            ss = SturmModule.getSturmSequence(polynom)
            counter = [0.0, 0, 0]
            for (i, pi) in enumerate(ss)                
                cfsi = coeffs(pi)
                bs = PolynomialUtility.getBitSizeOfVector(cfsi)                
                counter[1] = ((counter[1] * (i-1)) +bs)/i
                bs > counter[2] && (counter[2]=bs)
                (i==1) && (counter[3] = bs)
                bs < counter[3] && (counter[3]=bs)
                
            end
            itervals, cnt = SturmModule.findIntervals(ss)
            println("$(tp)-$(cluster)-$(index) bisection: $(cnt[1]) bs mean: $(round(counter[1])) bs max: $(round(counter[2])) bs min: $(round(counter[3]))")
        end
        println("")
    end

end
#= vars = Dict("typ"=> ["int", "rat", "irr", "coe", "mig", "mix"],
"deg"=>[10, 15, 20, 30, 50, 100],
"bs"=>[50,70,100,150,200,500,1000],
"alg"=>["v","s","o"]
) =#
function  tt()
    dict = DataSet.readJSONData("ds3.json")
    R, x = PolynomialRing(QQ, "x") 
    tp = ["int"]#, "rat", "irr", "coe", "mig", "mix"]
    dg = [10, 15, 20, 30, 50, 100]
    bss = [50, 70, 100, 150, 200, 500, 1000]
    for deg in dg 
        for ti in tp
            for bs in bss
                cluster ="$deg-$bs"   
                println("$ti $cluster")             
                cls =get(dict[ti],cluster,[])
                for ii = 1:5#length(cls)
                    if(length(cls)>ii)
                        cfs = DataSet.getPolynomialCoefficients(dict, ti, cluster, ii)
                        bsc = PolynomialUtility.getBitSizeOfVector(cfs)
                        squareFree = PolynomialUtility.isSquareFree(Polynomial(cfs))
                        degc = length(cfs)-1
                        op = R(cfs)
                        rts = Oscar.roots(op, QQBar)

                        if(deg!= degc || bs!= bsc || length(rts)!=deg || !squareFree)
                            println("Wrong data")
                            println("deg $deg bs $bs i $ii degc $degc bsc $bsc")
                            println("cfs: $cfs")
                            break
                        end
                    end
                    
                end
            end
        end
    end
end

tt()





#VincentDetail("ds.json",  20,  130, 10)
#sturmDetail("ds.json",  20,  130, 10)
#cg()
#checkCorrectness("ds.json", ["int","rat","irr","coe","mig"], 20,1,20,  130,1,130, 5)

#dict = DataSet.readJSONData("ds.json")
#println(DataSet.getCluster(dict,"rat","10-80")[1])

# cfs = DataSet.parsePolynomial(" 11, 6//7, 3//2")
# println("cfs: $(typeof(cfs)) $cfs")
# cfs2 = [BigInt(11)//7, 6//5, BigInt(3)]
# println("cfs2: $(typeof(cfs2)) $cfs2")
#checkCorrectness("ds.json", ["irr"], 20,1,20,  120,1,120, 1)