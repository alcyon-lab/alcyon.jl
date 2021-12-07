using Polynomials
include("CF.jl")
"""
    minusremainder(polynom::Polynomial, divisor::Polynomial)
Divides polynom to divisor and return minus of remiander polynomial
# Examples
```julia-repl
julia> minusRemainder(Polynomial([1//1, - 7//2, 2//1, - 3//1]),Polynomial([-7//2, 4//1, - 9//1]))
Polynomial(-20//27 + 55//27*x)
```
"""
function minusRemainder(polynom::Polynomial, divisor::Polynomial)
    rem=Polynomial(polynom)
    dif=length(rem)-length(divisor)
    step=1
    while(dif>=0)
        rate=leading(rem)/leading(divisor)
        minp=rate*Polynomial([0,1])^(dif)
        rem=rem-minp *divisor
        dif=length(rem)-length(divisor)
        step= step +1
    end
    return -rem
end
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
        p3=minusRemainder(p1,p2)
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
    for i=1:length(changeList)
        dif=changeList[i]-prev
        if dif!=0
            rootCountString= "between "* string(limits[i-1])* " and "* string(limits[i])* " there are "* string(abs(dif))* " roots"
            push!(returnString, rootCountString)
        end
        prev=changeList[i]
    end
    return join(returnString)
end


function SturmDemo()
    println("Sturm Demo")
    sequenceOfPolynomial=getSturmSequence(Polynomial([1, -7//2, 2, -3]))
    print(checkSturmSequence(sequenceOfPolynomial, [-10,-1, 0, 1, 10]))
end

#SturmDemo()
