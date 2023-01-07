module DataSet
using Polynomials
using StringBuilders

include("FileUtility.jl")

T=BigInt

RegexRational=r"[+-]?\d+[//]+\d+"
signGenerator = () -> (rand(0:1) == 0) ? -1 : 1
integerGenerator = (max,min=0) -> T(rand(min:max))
rationalGenerator = (max,min=0) -> integerGenerator(max,min) // integerGenerator(max,1)
mixedGenerator = (max,min=0) -> integerGenerator(max,min) // ((rand(0:1) == 0) ? integerGenerator(max,1) : 1)  
irrationalGenerator = (max,index) -> [mixedGenerator(max,1), 1//integerGenerator(index,1)]
rootToString = (root) -> string("(",root[1],")^(",root[2],")")
isRational = (str::AbstractString) -> occursin(RegexRational, str)
parseRational = (str::AbstractString) -> (spl= split(string(match(RegexRational,str).match),"//"); return parseInteger(spl[1]) // parseInteger(spl[2])) 
parseInteger = (str::AbstractString) ->  parse(T, strip(str))




mutable struct TestPolynomial
    polynom:: Polynomial
    roots:: Set{Vector{Rational}}
    sPolynom:: String
    sRoots:: String
end

mutable struct TestSet
    list:: Vector{TestPolynomial}
    sSet:: String
end


""" 
Creates polynomial with pair or one root
[3,1] corresponds to 3
[3,2] corresponds to sqrt(3)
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

function generateRoots(degree::Int, radicandLimit:: Int, indexlimit::Int)
    totalDegree=0
    roots =Set{Vector{Number}}()
    while(true)
        root = irrationalGenerator(radicandLimit,indexlimit)    
        rootDegree=   denominator(root[2])
        totalDegree = totalDegree + rootDegree
        #(denominator(root[2])%2==1) && (root[1] = root[1] * signGenerator())
        duplicate= false
        for (i, item) in enumerate(roots)
            rootDegree = 1/root[2]
            itemDegree = 1/item[2]
            
            rootValue=root[1]^(root[2])
            itemValue=item[1]^(item[2])
            #println("root : ",root," ",rootValue," ",item," ",itemValue)
            if(rootValue==itemValue || itemValue^itemDegree== rootValue^itemDegree || itemValue^rootDegree==rootValue^rootDegree )
                #root!=item &&  println("duplicate root ", root, " existing ", item )
                rootValue!=itemValue &&  println("duplicate root ", root, " existing ", item )
                duplicate=true
            end
        end
        duplicate && continue        
        totalDegree > degree && break        
        push!(roots,root)
    end
    return roots
end

function getTestPolynomial(polynom:: Polynomial,roots:: Set{Vector{Number}})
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
        item=line2[i]
        push!(rootsSet, [parseRational(match(r".+(?=\^)",item).match),  parseRational(match(r"(?<=\^).+",item).match)])
    end     
    p= Polynomial(coef)    
    sPolynom = join(map( item -> string(item) ,coeffs(p)),", ")
    vec= [item for item in rootsSet]
    sRoots = join(map(item -> rootToString(item), vec ),", ")
    return TestPolynomial(p,rootsSet,sPolynom,sRoots)
end

function generateSet(count:: Int, degree::Int, radicandLimit:: Int,  indexLimit:: Int )
    vec= Vector{TestPolynomial}()
    sb= StringBuilder()
    for i=1:count
        roots= generateRoots(degree, radicandLimit,indexLimit)
        tp= getTestPolynomial( getPolynomialwithRoots(roots), roots )
        push!(vec,tp)
        append!(sb, string("{",tp.sPolynom, "\n", tp.sRoots,"}\n\n"))
    end
    ts= TestSet(vec,String(sb))
    return ts    
end

function readSet(fileName:: AbstractString)
    read = FileUtility.readFromFile(fileName)
    spl = split(read,"\n\n")
    vec= Vector{TestPolynomial}()
    for i=1:lastindex(spl)
        if(length(spl[i])>2)
            tp= getTestPolynomial(spl[i])
            push!(vec, tp)
        end
    end
    return TestSet(vec,read)
end
function  saveSets(fileName:: AbstractString)    
    count =5
    degree =10
    coefficientlimit = 5
    indexLimit= 3
    irr = generateSet(count, degree, coefficientlimit, indexLimit)
    FileUtility.writeToFile(fileName ,irr.sSet)
end
end

#set = DataSet.readSet("t1.txt")
#DataSet.saveSets("t1.txt")

using Test
using Polynomials

#getPolynomialwithARoot
@test coeffs(DataSet.getPolynomialwithARoot([3//1, 1//2]))==[-3//1, 0//1, 1//1]
@test coeffs(DataSet.getPolynomialwithARoot([3//1, 1//1]))==[-3//1, 1//1]
@test coeffs(DataSet.getPolynomialwithARoot([3//7, 1//1]))==[-3//7, 1//1]
@test coeffs(DataSet.getPolynomialwithARoot([-3//7, 1//1]))==[3//7, 1//1]
@test coeffs(DataSet.getPolynomialwithARoot([11//23, 1//3]))==[-11//23, 0//1, 0//1, 1//1]
@test coeffs(DataSet.getPolynomialwithARoot([-5//1, 1//4]))==[5//1, 0//1, 0//1, 0//1, 1//1]

#getPolynomialwithRoots
@test coeffs(DataSet.getPolynomialwithRoots( Set([[-5//1, 1//1],[5//1, 1//1]]) ))==[-25//1, 0//1, 1//1]

@test coeffs(DataSet.getPolynomialwithRoots( Set([[2//1, 1//1], [2//1, 1//1]])))==[ -2//1, 1//1]  #Single root
@test coeffs(DataSet.getPolynomialwithRoots( Set([[2//1, 1//1], [2//1, 1//1], [2//1, 1//1]])))==[ -2//1, 1//1]  #Single root
@test coeffs(DataSet.getPolynomialwithRoots( Set([[9//5, 1//3], [2//1, 1//2], [2//1, 1//2], [2//1, 1//2], [9//5, 1//3]])))==[18//5, 0//1, -9//5, -2//1, 0//1, 1//1] #Single root

@test coeffs(DataSet.getPolynomialwithRoots( Set([[4//1, 1//2] ])))==[ -4//1, 0//1, 1//1]  
@test coeffs(DataSet.getPolynomialwithRoots( Set([[2//1, 1//1], [-2//1, 1//1]])))==[ -4//1, 0//1, 1//1] 
@test coeffs(DataSet.getPolynomialwithRoots( Set([[4//1, 1//2], [2//1, 1//1], [-2//1, 1//1]]))) != [ -4//1, 0//1, 1//1]  #Not Single root


@test coeffs(DataSet.getPolynomialwithRoots( Set([[9//5, 1//3], [2//1, 1//2]])))==[18//5, 0//1, -9//5, -2//1, 0//1, 1//1]
@test coeffs(DataSet.getPolynomialwithRoots( Set([[9//1,1//2], [6//7,1//3]])))==[54//7, 0//1, -6//7, -9//1, 0//1, 1//1]
@test coeffs(DataSet.getPolynomialwithRoots( Set([[3//1,1//1], [2//1,1//1], [2//3,1//3]   ])))==[ -4//1, 10//3, -2//3, 6//1, -5//1, 1//1]

