
using Polynomials
using Oscar
using StringBuilders

#include("../IntervalCheck/IntervalCheck.jl")
include("OscarIntervalCheck.jl")
include("DataSet.jl")
#include("FileUtility.jl")
include("../src/Vincent/Vincent.jl")
include("../src/Sturm/Sturm.jl")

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

function checkCorrectnessSingle(sourceFile, type, degree, bitSize, index)
    println("Checking correctnes of polynomial :t($type)d($degree)bs($bitSize)i($index)")
    dict = DataSet.readJSONData(sourceFile)  

    cluster = "$degree-$(bitSize)"
    cfs = DataSet.getPolynomialCoefficients(dict, type, cluster, index)
    polynom = Polynomial(cfs)
    #println(polynom)
    #println(typeof(cfs))
    #[println("i: $i $n $(typeof(n))") for (i,n) in enumerate(cfs)]
    
    R, x = PolynomialRing(QQ, "x") 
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
        println("Vincent interval: $intervalVincent")
        println("real roots: $realRoots")
        println("$(type)-$(cluster)-$index")  
        println("Vincent intervals not correct") 
        return
    end 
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

#cg()
#checkCorrectness("ds.json", ["int","rat","irr","coe","mig"], 20,1,20,  130,1,130, 5)

#dict = DataSet.readJSONData("ds.json")
#println(DataSet.getCluster(dict,"rat","10-80")[1])

# cfs = DataSet.parsePolynomial(" 11, 6//7, 3//2")
# println("cfs: $(typeof(cfs)) $cfs")
# cfs2 = [BigInt(11)//7, 6//5, BigInt(3)]
# println("cfs2: $(typeof(cfs2)) $cfs2")
checkCorrectness("ds.json", ["int","rat","irr","coe","mig"], 20,1,20,  130,1,130, 5)