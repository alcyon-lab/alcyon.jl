module VincentTest
using Polynomials
using Test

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
        return (interval[1]< root) & (root< interval[2])
    end
    if(interval[2]<interval[1])
        return (interval[2]< root) & (root< interval[1])
    end
end
""" 
Checks whether for each root there exists one and only one interval
"""
function checkRoots(roots,intervals)
    #list=[]
    println(" ")
    countOfRoots=zeros(lastindex(intervals))
    for i=1:lastindex(roots)
        j=1
        root= roots[i][1]^(1/roots[i][2])
        rootFound=false
        while (j<=length(intervals))                  
            if(roots[i][2]%2==0)
                if(isInInterval(-root,intervals[j]))
                    countOfRoots[j]=countOfRoots[j]+1
                    rootFound=true
                    println(-root,"in (", intervals[j][1]," , ",intervals[j][2],") ")
                end
            end
            if(isInInterval(root,intervals[j]))
                countOfRoots[j]=countOfRoots[j]+1
                rootFound=true
                println(root," in (", intervals[j][1]," , ",intervals[j][2],") ")
            end
            j=j+1
        end
        if(!rootFound)
            println("not found root: ",root)
            return false
        end
    end
    for i= 1: lastindex(countOfRoots)
        if(countOfRoots[i]!=1)
            return false
        end
    end
    return true
end
""" 
Creates polynomial with pair or one root
[3,1] corresponds to 3
[3,2] corresponds to sqrt(3)
[3,3] corresponds to cuberoot(3)
"""
function getIrrationalPolynomial(root::Vector{T}) where T<:Number
    rootBase =root[2]
    r=root[1]
    #coef::Array{T,1}
    coef=[-r]
    for i= 2:rootBase
        push!(coef,0)
    end
    push!(coef,1)
    return Polynomial(coef)
end
""" 
Creates single polynomial with all irrational roots
"""
function getPolynom(irrationalRoots::Vector{Vector{T}}) where T<:Number
    p =Polynomial([1])
    for i=1:lastindex(irrationalRoots)
        p= p * getIrrationalPolynomial(irrationalRoots[i])
    end
    return p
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

""" 
Creates polynomial with roots and check CF intervals.
"""

function check(irrationalRoots::Vector{Vector{T}}) where T<:Number
    p=getPolynom(irrationalRoots)    
    intervals= VincentModule.Vincent(p)
    if(!notOverlapping(intervals)) 
        println("overlap: ",intervals)
        return false
    end
    result= checkRoots(irrationalRoots,intervals)
    return result
end

#=
@test check([[1//2,2],[1,1],[3//2,1]]) 
@test check([[1//2,1],[-1,1],[3//2,1]])
@test check([[5,2],[-1,1],[-2,1]])
@test check([[5,2],[-1,1],[1,1]])
@test check([[5,2],[-1,1],[3//2,1]])
@test check([[5,2],[-1,1],[3//2,1],[7,2],[1//2,1]])
@test check([[5,2],[-1,1],[3//2,1],[7,2],[1//2,1]])
@test check([[-3//2,1],[5,2],[1,1],[3//2,1],[7,2],[1//2,1]])
@test check([[1//2,1],[3//2,1],[2,1],[-3,1],[5,2]])
@test check([[1//2,1],[3//2,1]]) 
@test check([[-3//2,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1] ])
@test check([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1]])
@test check([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[87//93,1]])
@test check([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[23//19,1]])
@test check([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[23//19,1]])

@test check([[-3//2,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1],[7,2] ])

@test check([[Rational{Int128}(-3//2) ,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1],[7,4] ])
=#

end


