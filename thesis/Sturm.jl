module SturmModule
using Polynomials
include("PolynomialUtility.jl")



"""
    getSturmSequence(polynom::Polynomial)
returns Sturm sequence of polynomial.
# Examples
```julia-repl
julia> getSturmSequence(Polynomial([1, -7//2, 2, -3]))
Any[Polynomial(1//1 - 7//2*x + 2//1*x^2 - 3//1*x^3), Polynomial(-7//2 + 4//1*x - 9//1*x^2), Polynomial(-20//27 + 55//27*x), Polynomial(783//242)]
4-element Vector{Any}:
 Polynomial(1//1 - 7//2*x + 2//1*x^2 - 3//1*x^3)
 Polynomial(-7//2 + 4//1*x - 9//1*x^2)
 Polynomial(-20//27 + 55//27*x)
 Polynomial(783//242)
```
"""
function getSturmSequence(polynom::Polynomial)
    sturmSequence=[]
    p1=polynom
    p2=derivative(p1)
    push!(sturmSequence,p1)
    while(length(p2)>1)
        push!(sturmSequence,p2)
        p3=PolynomialUtility.minusRemainder(p1,p2)
        p1=p2
        p2=p3
    end
    push!(sturmSequence,p2)
    return sturmSequence
end
"""
    function checkSturmSequence(sturmSequence::Vector, limits::Vector)
Checks sign changes in Sturm sequence and returns the result as string
# Examples
```julia-repl
julia> getSturmSequence(Polynomial([1, -7//2, 2, -3]))
Any[Polynomial(1//1 - 7//2*x + 2//1*x^2 - 3//1*x^3), Polynomial(-7//2 + 4//1*x - 9//1*x^2), Polynomial(-20//27 + 55//27*x), Polynomial(783//242)]
4-element Vector{Any}:
 Polynomial(1//1 - 7//2*x + 2//1*x^2 - 3//1*x^3)
 Polynomial(-7//2 + 4//1*x - 9//1*x^2)
 Polynomial(-20//27 + 55//27*x)
 Polynomial(783//242)
```
"""
function signCount(sturmSequence, point)
    valueVector =[]
    for i=1: lastindex(sturmSequence)
        push!(valueVector, sturmSequence[i](point))
    end
    sc= PolynomialUtility.signCount(valueVector)
    #println("at ",point," ",sc)
    return sc
end
#=
function checkSturmSequence(sturmSequence::Vector, limits::Vector)
    returnString=[]
    push!(returnString, join(sturmSequence,"\n") * "\n")
    changeList=[]
    for i=1:length(limits)
        checkPoint=limits[i]
        push!(returnString,string(checkPoint) * "\t")
        signChange=0
        isFirst=true
        prevSign=""
        for j=1:length(sturmSequence)
            polynom=sturmSequence[j]
            val=polynom(checkPoint)
            if(val>0)
                sign="+"
            elseif(val==0)
                sign="0"
            else
                sign="-"
            end
            push!(returnString,sign)
            if(isFirst)
                isFirst=false
                prevSign=sign
            else
                if(sign!=prevSign && prevSign!="0" && sign!="0")
                    signChange=signChange+1
                end
                if(sign!="0")
                    prevSign=sign
                end
            end
        end
        push!(changeList,signChange)
        signChangeString=" sign change: "* string(signChange)* "\n"
        push!(returnString, signChangeString)
    end
    prev=changeList[1]
    for i=1:lastindex(changeList)
        dif=changeList[i]-prev
        if dif!=0
            rootCountString= "between "* string(limits[i-1])* " and "* string(limits[i])* " there are "* string(abs(dif))* " roots"
            push!(returnString, rootCountString)
        end
        prev=changeList[i]
    end
    return join(returnString)
end
=#


function bisection(sturmSequence, lower, sc_lower, upper, sc_upper,intervals)
    if(upper-lower>2)
        mid= round(Int128,(upper+lower)*Float64(0.5))
    else
        mid = Rational{Int128}(upper+lower) *(1//2)
    end    
    sc_mid = signCount(sturmSequence,mid) 
    if(sc_mid<sc_lower)
        if(sc_mid==sc_lower-1)
            if(sturmSequence[1](mid)==0)
                push!(intervals,[mid,mid])
            else
                push!(intervals,[lower,mid])
            end            
        else
            bisection(sturmSequence, lower, sc_lower,  mid, sc_mid, intervals)
        end
    end
    if(sc_upper<sc_mid)
        if(sc_upper==sc_mid-1)
            if(sturmSequence[1](upper)==0)
                push!(intervals,[upper,upper])
            else
                push!(intervals,[mid,upper])
            end
        else
            bisection(sturmSequence, mid, sc_mid, upper, sc_upper, intervals)
        end
    end
    
end

function findIntervals(sturmSequence)
    sc_minus_inf = signCount(sturmSequence,-1//0)
    sc_zero = signCount(sturmSequence,0)
    sc_inf = signCount(sturmSequence,1//0)
    intervals=Vector{Vector{Number}}()
    upper = PolynomialUtility.PUB(sturmSequence[1])
    lower = -upper    
    if(sc_zero < sc_minus_inf)
        if(sc_zero == sc_minus_inf-1)
            push!(intervals,[-1//0,0//1])
        else
            lower = - PolynomialUtility.PUB(PolynomialUtility.minusPolynomial(sturmSequence[1]))
            while( signCount(sturmSequence,lower)<sc_minus_inf )
                lower= 2* lower
            end
            bisection(sturmSequence,lower,sc_minus_inf,0,sc_zero,intervals)
        end
    end

    if(sc_inf < sc_zero)
        if(sc_inf == sc_zero-1)
            push!(intervals,[0//1,1//0])
        else
            upper = PolynomialUtility.PUB(sturmSequence[1])
            while( signCount(sturmSequence, upper)>sc_inf )
                upper= 2* upper
            end
            bisection(sturmSequence,0,sc_zero,upper,sc_inf,intervals)
        end
    end
    return intervals
    

end
function Sturm(polynom:: Polynomial)
    sturmSequence = getSturmSequence(polynom)
    intervals= findIntervals(sturmSequence)
    return intervals
end
function cnt(sturmSequence, value)
    println(value," count: ", signCount(sturmSequence,value))
end


function SturmDemo()
    sturmSequence = getSturmSequence(Polynomial([BigInt(24)//5, 0//1, -6//1, -52//5, 6//5, 13//1, 4//1, -13//5, -5//1, 0//1, 1//1]))
    println(sturmSequence)
    cnt(sturmSequence,-1//0)
    for i=-2:4
        cnt(sturmSequence,i)
        cnt(sturmSequence,i+1//2)
        cnt(sturmSequence,i+3//4)
        
    end  
    cnt(sturmSequence,1//0)


    #println(lower, "\t\t",sc_lower, "\t\t",upper, "\t\t",sc_upper,"\t\t",intervals)

end

#SturmDemo()
end