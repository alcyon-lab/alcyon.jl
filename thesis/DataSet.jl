module DataSet
using Polynomials
using StringBuilders

include("VincentTest.jl")
include("FileUtility.jl")

RegexRational=r"[+-]?\d+[//]+\d+"
signGenerator = () -> (rand(0:1) == 0) ? -1 : 1
integerGenerator = (max,min=0) -> rand(min:max) 
rationalGenerator = (max,min=0) -> integerGenerator(max,min) // integerGenerator(max,1)
mixedGenerator = (max,min=0) -> integerGenerator(max,min) // ((rand(0:1) == 0) ? integerGenerator(max,1) : 1)  
irrationalGenerator = (max,index) -> [mixedGenerator(max,1), 1//integerGenerator(index,1)]
rootToString = (root) -> string("(",root[1],")^(",root[2],")")
isRational = (str::AbstractString) -> occursin(RegexRational, str)
parseRational = (str::AbstractString) -> (spl= split(string(match(RegexRational,str).match),"//"); return parseInteger(spl[1]) // parseInteger(spl[2])) 
parseInteger = (str::AbstractString) ->  parse(Int64, strip(str))




mutable struct TestPolynomial
    polynom:: Polynomial
    roots:: Vector{Vector{Rational}}
    sPolynom:: String
    sRoots:: String
end

mutable struct TestSet
    set:: Vector{TestPolynomial}
    sSet:: String
end

function toFile(tp:: TestPolynomial, fileName::String)
    FileUtility.writeToFile(fileName, string(tp.sPolynom,"\n",tp.sRoots))
end

function generateIrrationalPolynomial(degree::Int, radicandLimit:: Int, indexlimit::Int)
    totalDegree=0
    p= Polynomial(1)
    roots =[]
    while(true)
        root = irrationalGenerator(radicandLimit,indexlimit)      
        totalDegree = totalDegree + denominator(root[2])
        totalDegree>degree && break
        (root[2]%2==1) && (root[1] = root[1] * signGenerator())
        p = p * VincentTest.getIrrationalPolynomial(root)
        push!(roots,root)
    end
    sPolynom = join(map( item -> string(item) ,coeffs(p)),", ")
    sRoots = join(map(item -> string( rootToString(item)), roots),", ")
    return TestPolynomial(p,roots,sPolynom,sRoots)
end

function toPolynomial(str:: AbstractString)
    lines = split(str,"\n")
    line1 = split(lines[1],",")
    coef = map( item -> isRational(item) ? parseRational(item) : parseInteger(item)  ,line1)    
    line2 = split(lines[2],",")
    roots = map(item ->[parseRational(match(r".+(?=\^)",item).match),  parseRational(match(r"(?<=\^).+",item).match)  ], line2)
    p= Polynomial(coef)    
    sPolynom = join(map( item -> string(item) ,coeffs(p)),", ")
    sRoots = join(map(item -> string( rootToString(item)), roots),", ")
    return TestPolynomial(p,roots,sPolynom,sRoots)
end

function generateSet(count:: Int, degree::Int, radicandLimit:: Int,  indexLimit:: Int )
    vec= Vector{TestPolynomial}()
    sb= StringBuilder()
    for i=1:count
        p= DataSet.generateIrrationalPolynomial(degree, radicandLimit,indexLimit)
        push!(vec,p)
        append!(sb, string("{",p.sPolynom, "\n", p.sRoots,"}\n\n"))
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
            tp= toPolynomial(spl[i])
            push!(vec, tp)
        end
    end
    TestSet(vec,read)
end

function  saveSets()
    count =20
    degree =10
    coefficientlimit = 10    
    rat = generateSet(count,degree,5,1)
    FileUtility.writeToFile("set_rat.txt",rat.sSet)
    
    rat2 = readSet("set_rat.txt")
    FileUtility.writeToFile("set_rat2.txt",rat2.sSet)
    
    irr = generateSet(count,degree,coefficientlimit,3)
    FileUtility.writeToFile("set_irr.txt",irr.sSet)
    
    irr2 = readSet("set_irr.txt")
    FileUtility.writeToFile("set_irr2.txt",irr2.sSet)
end
    
end




DataSet.saveSets()
