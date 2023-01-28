
using Polynomials
using Oscar
using StringBuilders
using JSON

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

#=                     tstart= time()
                    print("\t Sturm")
                    intervalSturm = sturmSolver(polynom)            
                    if(!OscarInterval.checkRootsCorrect(polynom, realRoots, intervalSturm))
                        println(polynom)
                        println("$(type)-$(cluster)-$index")                        
                        println("Sturm intervals not correct")
                        return
                    end 
                    println("\t finished $(time()-tstart)") =#
                    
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
    dtime = Dict()
    R, x = PolynomialRing(QQ, "x") 
    polynom = Polynomial(cfs)

    tstart= time()
    print("\t Oscar")
    oscarPoly = R(cfs)
    rootsAll =  Oscar.roots( oscarPoly, QQBar)
    realRoots = filter(r -> isreal(r), rootsAll ) 
    otime= time()-tstart
    dtime["o"] =  otime
    println("\t finished $otime")     

#= 
    if(!PolynomialUtility.isSquareFree(polynom))
        println("Not squarefree: ",polynom)
        return false, "Not squarefree: "
    end
    if(cfs[1]==0)
        println("Has trivial root 0: ")
        return false, "Has trivial root 0: "
    end =#

    tstart= time()
    print("\t Vincent")
    intervalVincent = vincentSolver(polynom)
     if(!OscarInterval.checkRootsCorrect(polynom, realRoots, intervalVincent))
        println(polynom)
        #println("$(type)-$(cluster)-$index")  
        println("Vincent intervals not correct")
        return false
    end   
   vtime= time()-tstart
    dtime["v"] =  vtime  
    println("\t finished $vtime") 


#=     tstart= time()
    print("\t Sturm")    
    intervalSturm = sturmSolver(polynom)         
    if(!OscarInterval.checkRootsCorrect(polynom, realRoots, intervalSturm))
        println(polynom)
        #println("$(type)-$(cluster)-$index")                        
        println("Sturm intervals not correct")
        return false
    end   
    stime= time()-tstart
    dtime["s"] =  stime
    println("\t finished $stime") =#

   println("Interval correct")

    return true, dtime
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

function  tt()
    dict = DataSet.readJSONData("ds3.json")
    R, x = PolynomialRing(QQ, "x") 
    tp = ["int"]#, "rat", "irr", "coe", "mig", "mix"]
    dg = [10, 15, 20]#, 30, 50, 100]
    bss = [50]#, 70, 100, 150, 200, 500, 1000]
    for deg in dg 
        for ti in tp
            for bs in bss
                cluster ="$deg-$bs"   
                             
                cls =get(dict[ti],cluster,[])
                for ii = 1:1#length(cls)
                    if(length(cls)>ii)
                        println("$ti $cluster")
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
function writeLog(textToLog, logFile="correct/log.txt")
    rd = FileUtility.readFromFile(logFile)
    FileUtility.writeToFile(logFile,"$rd$textToLog")
end
function getsetName(types,degs,bss,solvers,toindex)
    return "[$(join(types,"-"))]d[$(join(degs,"-"))]b[$(join(bss,"-"))]s[$(join( solvers,"-"))][$toindex]"
end
function cGroup(sourceFile, types, degs, bss, solvers, toindex)
    setName = getsetName(types,degs,bss,solvers,toindex)
    println("Correctnes check for set of polynomials $setName")
    writeLog("$setName")
    tstart = time()
    dict = DataSet.readJSONData(sourceFile)  
    intCount = 0
    ratCount = 0
    irrCount = 0
    polynomCount = 0
    degreCount = 0
    multipleRoots = 0
    zeroRoot = 0
    for type in types
        for degree in degs
            for bitSize in bss
                cluster = "$degree-$(bitSize)"
                println(cluster)
                cls = DataSet.getCluster(dict,type,cluster)
                if(length(cls)>1)
                    
                    for ii = 1:toindex
                        #println("$type-$cluster-$ii")
                        coefs = DataSet.parsePolynomial(cls[ii])
                        oscarRealRoots = getOscarRealRoots(coefs)
                        intCount = intCount + length(filter(item-> isInteger(item), oscarRealRoots ))
                        ratCount = ratCount + length(filter(item-> isRational(item), oscarRealRoots ))
                        irrCount = irrCount + length(filter(item-> isIrrational(item), oscarRealRoots ))
                        polynomCount = polynomCount +1
                        degreCount = degreCount + (length(coefs)-1)

                        polynom = Polynomial(coefs)
                        if(!PolynomialUtility.isSquareFree(polynom))
                            println("multiple root: $degree-$bitSize $ii")
                            multipleRoots = multipleRoots +1
                        end
                    
                        if(coefs[1]==0)
                            println("zero root: $degree-$bitSize $ii")
                            zeroRoot = zeroRoot+1
                        end



                    end 
                else
                    
               end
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

end

function parseRationalOscarRoot(str)
    rroot = r"(?<=Root)\s*[\-]?\d*\.\d*[e*[\-\+]*\d*]?\s*(?=of)"
    if(occursin(rroot,str))
        rt = strip(string(match(rroot,str).match))        
        floatVal = parse(Float64,rt)
        intVal = floor(Int64,floatVal)
        isInteger = (floatVal==intVal)
        return isInteger
    else
        return "unknown"
    end
    #parseRational = (str::AbstractString) -> (spl= split(string(match(RegexRational,str).match),"//"); 
end

isRational = (oscarRoot) -> occursin(r"of\s*\d+x\s*[-+]",string(oscarRoot))
isIrrational = (oscarRoot) -> occursin(r"of\s*\d*x\^\d+",string(oscarRoot))
isInteger = (oscarRoot) -> occursin(r"of\s*x\s*[-+]",string(oscarRoot))

function showOthers(cfs, isOfType)
    R, x = PolynomialRing(QQ, "x") 
    oscarPoly = R(cfs)
    rootsAll =  Oscar.roots( oscarPoly, QQBar)
    realRoots = filter(r -> isreal(r), rootsAll)
    count=0
    countInt=0
    for ri in realRoots         
        if(!isOfType(ri))
            println("$ri not suitable type")
            #countInt=countInt+1
        end 
     end
end
function getOscarRealRoots(cfs)
    R, x = PolynomialRing(QQ, "x") 
    oscarPoly = R(cfs)
    rootsAll =  Oscar.roots( oscarPoly, QQBar)
    realRoots = filter(r -> isreal(r), rootsAll)
    return realRoots
end


function checkRationalRoots(cfs)
    R, x = PolynomialRing(QQ, "x") 
    oscarPoly = R(cfs)
    rootsAll =  Oscar.roots( oscarPoly, QQBar)
    realRoots = filter(r -> isreal(r), rootsAll)
    count=0
    countInt=0
    for ri in realRoots        
        isint = parseRationalOscarRoot(string(ri))
        warn = isint ? "\t\t INTEGER!!!!!!!!" : ""
        count= count+1
        if(isint)
            println("$ri $warn")
            countInt=countInt+1
            #return false
        end    
        #println("$ri")        
    end
    return true
    #
end 
function checkbitsize(cfs)
    println(PolynomialUtility.getBitSizeOfVector(cfs))
end

function removePlynom(type, degree, bitSize, fromfile, tofile)
    dict = DataSet.readJSONData(fromfile)  
    cluster = "$degree-$bitSize"
    println(cluster)
    cls = DataSet.getCluster(dict,type,cluster)
    i=1
    while i<100
        coefs = DataSet.parsePolynomial(cls[i])
        polynom = Polynomial(coefs)
        if(!PolynomialUtility.isSquareFree(polynom))
            println("multiple root: $degree-$bitSize $i")
            deleteat!(cls,i)
        elseif(coefs[1]==0)
            println("zero root: $degree-$bitSize $i")
            deleteat!(cls,i)
        else
            i=i+1
        end
    end 
    println(length(cls))  
    FileUtility.writeToFile(tofile, JSON.json(dict))   
end



function c27()
    fname = "ds4/ds5.json"
    type = "int"
    degree = 20 #20
    bitsize = 100 #130
    index = 82  #20  
    dict = DataSet.readJSONData(fname)
    cluster = DataSet.getCluster(dict, type, "$degree-$(bitsize)")
    
    cfs = DataSet.parsePolynomial(cluster[index])
    #println("$index:  $cfs")
    icorrect, dtime = checkSingle(cfs)
    
    for i =1:index


    end
    
    #writeLog("$type-$degree-$bitsize-$index\t$dtime\n")
    
    
end

c27()
#cGroup("ds.json", ["irr"], [10,11,12,13,14,15,16,17,18,19,20], [80,90,100,110,120,130], [], 100, checkbitsize)
#cGroup("ds.json", ["irr"], [10,11,12,13,14], [80], [], 100, checkbitsize)
#cGroup("ds4/ds4.json", ["irr"], [10,12,15,20,30], [50,70,100,150,200], [], 1)

#cGroup("ds4/ds5.json", ["rat"], ds, bs, [], 100)
# cGroup("ds4/ds5.json", ["rat"], ds, bs, [], 100)
# cGroup("ds4/ds5.json", ["irr"], ds, bs, [], 100)
# cGroup("ds4/ds5.json", ["mix"], ds, bs, [], 100)
#cGroup("ds4/ds5.json", ["coe"], ds, bs, [], 100)
#removePlynom("mix", 30, 70, "ds4/ds5.json", "ds4/ds5.json")
#tt()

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