module IntervalModule
using Polynomials

using StringBuilders


include("../DataSet/PolynomialWithRoots.jl")
include("../DataSet/DataSet.jl")
include("../PolynomialUtility/PolynomialUtility.jl")
include("../Vincent/Vincent.jl")
include("../Sturm/Sturm.jl")


vincentSolver = (polynom) ->  VincentModule.Vincent(polynom)
sturmSolver = (polynom) -> SturmModule.Sturm(polynom)


T = Int128
""" 
Checks whether a number is in interval
"""
function isInInterval(vec, interval) 
    rootDegree= 1//vec[2]
    pow1 = interval[1]
    pow2 = interval[2]
    for i=2:rootDegree
        pow1 = pow1 * interval[1]
        pow2 = pow2 * interval[2]
    end
    if(rootDegree%2==1)
        return isPowerInInterval(vec[1],[pow1, pow2])
    else
        signint1 = interval[1]>0 ? 1 : -1
        signint2 = interval[2]>0 ? 1 : -1
        return isPowerInInterval(vec[1], [signint1 * pow1, signint2 * pow2])
    end

end

function isPowerInInterval(root, interval) 
    if(interval[1]==interval[2])
        return root== interval[1]
    end
    if(interval[1]<interval[2])
        return (interval[1]< root) && (root< interval[2])
    end
    if(interval[2]<interval[1])
        return (interval[2]< root) && (root< interval[1])
    end

end

""" 
Checks whether for each root there exists one and only one interval
"""
function checkRoots(roots,intervals)
    sb=StringBuilder()
    countOfRoots=zeros(lastindex(intervals))
    for (i, item) in enumerate(roots)
         root = item 
        rootDegree = denominator(item[2])
        second = (rootDegree % 2 == 0) ? 2 : 1        
        for i=1:second
            rootFound=false
            (i == 2) && (root= [-1*root[1],root[2]])            
            j=1
            while (j<=length(intervals))
                if(isInInterval(root,intervals[j]))
                    countOfRoots[j]=countOfRoots[j]+1
                    rootFound=true
                    append!(sb, string(root," " ,PolynomialWithRoots.rootToString(item) ," in (", intervals[j][1]," , ",intervals[j][2],")\n") )
                end
                rootFound && break
                j=j+1
            end
            if(!rootFound)
                append!(sb, string("not found root: ", root," " ,PolynomialWithRoots.rootToString(item),"\n") )
                return false, String(sb)
            end
        end
    end
    for i= 1: lastindex(countOfRoots)
        if(countOfRoots[i]!=1)
            append!(sb, string("in interval ",intervals[i], " there are ", countOfRoots[i]  ," roots\n") )
            return false, String(sb)
        end
    end
    return true, String(sb)
end
#=
function checkIntervalSignCount(polynom, interval)
    if(interval[1]==interval[2])
        return (polynom(interval[1])==0)
    else
        p1 = PolynomialUtility.transformation(polynom, interval[1])
        p2 = PolynomialUtility.transformation(polynom, interval[2])
        sc1 =  PolynomialUtility.signCount(p1)
        sc2 = PolynomialUtility.signCount(p2)
        if(sc1>sc2 && (sc1-sc2-1)%2==0)
            return true
        else            
            println("sc1: $(sc1) sc2: $(sc2) transformed polys:")
            println(p1)
            println(p2)
            return false
        end
    end
end

function checkRootsCorrectAlternative(polynom, solver)
    if(!PolynomialUtility.isSquareFree(polynom))
        println("Not squarefree: ",polynom)
        return false
    end
    intervals =solver(polynom)
    if(!areIntervalsSorted(intervals)) 
        println("Not sorted intervals: ",intervals)
        return false
    end
    for i=1:lastindex(intervals)
        if(!(checkIntervalSignCount(polynom, intervals[i])))
            println("polynom: ", polynom)
            println("intervals: ", intervals)
            println("no root in interval [$(intervals[i][1])-$(intervals[i][2])]")
            return false
        end
    end
    return true
end=#

function checkRootsCorrect(polynom, roots, solver)
    if(!PolynomialUtility.isSquareFree(polynom))
        println("Not squarefree: ",polynom)
        return false
    end
    intervals =solver(polynom)
    if(!areIntervalsSorted(intervals)) 
        println("Not sorted intervals: ",intervals)
        return false
    end
    result = checkRoots(roots,intervals)
    if (!result[1])
        println("polynom: ", polynom)
        println("roots: ", roots)
        println("intervals: ", intervals)
        println(result[2])
        return false
    end
    return true
end

function areIntervalsSorted(intervals::Vector{Vector{T}}) where T<:Number
    for i= 1:lastindex(intervals)-1
        if( intervals[i][2] <intervals[i][1] || intervals[i+1][1]<intervals[i][2])
            return false
        end
    end
    return intervals[lastindex(intervals)][1] <= intervals[lastindex(intervals)][2]
end


end