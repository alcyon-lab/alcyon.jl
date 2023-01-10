module PolynomialWithRoots
using Polynomials
using StringBuilders

T=BigInt

signGenerator = () -> (rand(0:1) == 0) ? -1 : 1
integerGenerator = (max,min=0) -> T(rand(min:max))
#rationalGenerator = (num,den,min=0) -> integerGenerator(max,min) // integerGenerator(den,1)
mixedGenerator = (num, den, min=0) -> integerGenerator(num, min) // ((rand(0:1) == 0) ? integerGenerator(den ,1) : 1)  
irrationalGenerator = (num, den, index) -> [mixedGenerator(num, den, 1), 1//integerGenerator(index,1)]
rootToString = (root) -> string("(",root[1],")^(",root[2],")")

RegexRational=r"[+-]?\d+[//]+\d+"
isRational = (str::AbstractString) -> occursin(RegexRational, str)
parseRational = (str::AbstractString) -> (spl= split(string(match(RegexRational,str).match),"//"); return parseInteger(spl[1]) // parseInteger(spl[2])) 
parseInteger = (str::AbstractString) ->  parse(T, strip(str))

mutable struct TestPolynomial
    polynom:: Polynomial
    roots:: Set{Vector{Rational}}
    sPolynom:: String
    sRoots:: String
end


""" 
Creates polynomial with pair or one root
[3,1] corresponds to 3
[3,2] corresponds to sqrt(3) and -sqrt(2)
[3,3] corresponds to cuberoot(3)
"""
function getPolynomialwithARoot(root::Vector{T}) where T<:Number
    rootBase =denominator(root[2])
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
function getPolynomialwithRoots(roots::Set{Vector{T}}) where T<:Number
    p =Polynomial([1])
    for (i, item) in enumerate(roots)
        p= p * getPolynomialwithARoot(item)
    end
    return p
end

function generateCoeffs(degree::Int, numBound:: Int)
    coeffs = Vector{Rational{BigInt}}()
    for i=1:degree
        push!(coeffs, irrationalGenerator(numBound,1,1)[1] * signGenerator()  )
    end
    return coeffs
end

function generateRoots(degree::Int, numBound:: Int, denBound:: Int , indexBound::Int)
    totalDegree=0
    roots =Set{Vector{Rational}}()
    while(true)
        root = irrationalGenerator(numBound, denBound, indexBound)    
        rootDegree =   denominator(root[2])
        if(rootDegree==1)
            root[1] = signGenerator() * root[1]
        end
        totalDegree = totalDegree + rootDegree
        totalDegree > degree && break 
        duplicate = false
        for (i, item) in enumerate(roots)
            itemDegree = denominator(item[2])            
            rootValue = root[1]^(root[2])
            itemValue = item[1]^(item[2])
            if(rootValue==itemValue || itemValue^itemDegree== rootValue^itemDegree || itemValue^rootDegree==rootValue^rootDegree )
                #rootValue!=itemValue &&  println("duplicate root ", root, " existing ", item )
                duplicate=true
            end
        end
        duplicate && continue               
        push!(roots,root)
    end
    return roots
end

function getTestPolynomial(polynom:: Polynomial,roots:: Set{Vector{Rational}})
    vec= [item for item in roots]
    sPolynom = join(map( item -> string(item) ,coeffs(polynom)),", ")
    sRoots = join(map(item -> rootToString(item) ,  vec  ),", ")
    return TestPolynomial(polynom,roots,sPolynom,sRoots)
end

function getTestPolynomial(str:: AbstractString)
    lines = split(str,"\n")
    line1 = split(lines[1],",")
    coef = map( item -> isRational(item) ? parseRational(item) : parseInteger(item)  ,line1)    
    line2 = split(lines[2],",")
    rootsSet = Set{Vector{Number}}()
    for i=1: lastindex(line2)
        item = line2[i]
        if( !(occursin(r"d", item)) )
            push!(rootsSet, [parseRational(match(r".+(?=\^)",item).match),  parseRational(match(r"(?<=\^).+",item).match)])
        end        
    end     
    p= Polynomial(coef)    
    sPolynom = join(map( item -> string(item) ,coeffs(p)),", ")
    vec= [item for item in rootsSet]
    sRoots = join(map(item -> rootToString(item), vec ),", ")
    return TestPolynomial(p,rootsSet,sPolynom,sRoots)
end



end