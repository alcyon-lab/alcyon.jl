
using Polynomials
using Test
using StringBuilders



include("DataSet.jl")
include("PolynomialUtility.jl")
include("Vincent.jl")



T = Int128
""" 
Checks whether a number is in interval
"""
function isInInterval(root, interval)
    #root= sign*r[1]^r[2]
    if(interval[1]==interval[2])
        return root== Float64(interval[1])
    end
    if(interval[1]<interval[2])
        root == Float64(interval[2]) && return false
        return (interval[1]< root) & (root< interval[2])
    end
    if(interval[2]<interval[1])
        root == Float64(interval[1]) && return false
        return (interval[2]< root) & (root< interval[1])
    end
end
""" 
Checks whether for each root there exists one and only one interval
"""
function checkRoots(roots,intervals)
    sb=StringBuilder()
    countOfRoots=zeros(lastindex(intervals))
    for (i, item) in enumerate(roots)
          
        root= item[1]^(item[2])
        rootDegree = denominator(item[2])
        second = (rootDegree % 2 == 0) ? 2 : 1        
        for i=1:second
            rootFound=false
            (i == 2) && (root=-root)            
            j=1
            while (j<=length(intervals))
                if( (intervals[j][1]==intervals[j][2] && root== intervals[j][1]) || isInInterval(root,intervals[j]) )
                    countOfRoots[j]=countOfRoots[j]+1
                    rootFound=true
                    append!(sb, string(root," " ,DataSet.rootToString(item) ," in (", intervals[j][1]," , ",intervals[j][2],")\n") )
                end
                rootFound && break
                j=j+1
            end
            if(!rootFound)
                append!(sb, string("not found root: ", root," " ,DataSet.rootToString(item),"\n") )
                #return false, String(sb)
            end
        end
    end
    for i= 1: lastindex(countOfRoots)
        if(countOfRoots[i]!=1)
            append!(sb, string("in interval ",intervals[i], "there are ", countOfRoots[i]  ," roots\n") )
            return false, String(sb)
        end
    end
    return true, String(sb)
end

""" 
Checks whether the intervals are overlapping
"""
function notOverlapping(intervals::Vector{Vector{T}}) where T<:Number
    for i=1:lastindex(intervals)-1
      if(intervals[i][1]>intervals[i+1][1])
        return false
      elseif(intervals[i][1]==intervals[i+1][1])
        if(intervals[i][2]>=intervals[i+1][2])
          return false
        end
      end
    end
    return true
end

function checkSet(set::DataSet.TestSet)
    for i= 1:lastindex(set.list)
        intervals =VincentModule.Vincent(set.list[i].polynom)
        if(!notOverlapping(intervals)) 
            println("Overlap: ",intervals)
            return false
        end
        roots = set.list[i].roots
        result = checkRoots(roots,intervals)
        if (!result[1])
            println("polynom: ",set.list[i].polynom)
            println("roots: ",set.list[i].sRoots)
            println("intervals: ",intervals)
            println(result[2])
            return false
        end
    end
    return true

end



function checkVincent(roots::Set{Vector{T}}) where T<:Number
    p=DataSet.getPolynomialwithRoots(roots)    
    intervals= VincentModule.Vincent(p)
    if(!notOverlapping(intervals)) 
        println("Overlap: ",intervals)
        return false
    end
    result= checkRoots(roots,intervals)
    if (!result[1])
        println(result[2])
    end
    #println(results[2])
    return result[1]    
end

#@test isInInterval( -0.5773502691896257, [-2//3, -1//2])==true

@test checkSet(DataSet.readSet("set_irr.txt"))==true

@test checkSet(DataSet.readSet("set_rat.txt"))==true

#=
@test checkVincent(  Set([[9//5,1//2],[1,1],[3//2,1]])   )==true 


@test isInInterval(-1,[-1//0,0//1])==true
@test isInInterval(-((2//1)^(1//2)),[-1//0,0//1])==true

@test checkVincent( Set([[1//2,1//2],[1//1,1//1],[3//2,1//1]]) )==true 
@test checkVincent( Set([[1//2,1],[-1,1],[3//2,1]]) )==true
@test checkVincent( Set([[5,1//2],[-1,1],[-2,1]]))==true
@test checkVincent( Set([[5,1//2],[-1,1],[1,1]]))==true
@test checkVincent( Set([[5,1//2],[-1,1],[3//2,1]]))==true
@test checkVincent( Set([[5,1//2],[-1,1],[3//2,1],[7,1//2],[1//2,1]]))==true
@test checkVincent( Set([[5,1//2],[-1,1],[3//2,1],[7,1//2],[1//2,1]]))==true
@test checkVincent( Set([[-3//2,1],[5,1//2],[1,1],[3//2,1],[7,1//2],[1//2,1]]))==true
@test checkVincent( Set([[1//2,1],[3//2,1],[2,1],[-3,1],[5,1//2]]))==true
@test checkVincent( Set([[1//2,1],[3//2,1]])) ==true
@test checkVincent( Set([[-3//2,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1] ]))==true
@test checkVincent( Set([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1]]))==true
@test checkVincent( Set([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[87//93,1]]))==true
@test checkVincent( Set([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[23//19,1]]))==true
@test checkVincent( Set([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[23//19,1]]))==true
@test checkVincent( Set([[-3//2,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1],[7,2] ]))==true
@test checkVincent( Set([[Rational{Int128}(-3//2) ,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1],[7,4] ]))==true
=#