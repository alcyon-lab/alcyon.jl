using Polynomials
using StringBuilders

include("VincentTest.jl")

function writeToFile(fileName:: String, data:: String)
    file = open(fileName, "w")
    write(file, data)    
    close(file)
end

function readFromFile(fileName:: String):: String
    file = open(fileName, "r")
    readData = read(file,String)   
    close(file) 
    return readData
end

function getSet(count:: Int, degree:: Int, maxCoefficient:: Int, f::Function):: Vector{Polynomial}
    polynomialSet = Vector{Polynomial}()
    for i = 1:count
        push!(polynomialSet, generatePolynomial(degree,maxCoefficient,f))
    end
    return polynomialSet
end
    
function getPolynomial(coef:: AbstractString):: Polynomial
    filtered = replace(replace(coef, "["=>""),"]"=>"")
    spl= split(filtered, ",")
    coefficientVector = Array{Int}(undef, lastindex(spl))
    for i= 1: lastindex(spl)
        coefficientVector[i] = parse(Int64, strip(spl[i]))
    end
    return Polynomial(coefficientVector)
end

function getString(polynom:: Polynomial):: AbstractString
    return string(coeffs(polynom))
end

function setToFile(pSet:: Vector{Polynomial}, fileName:: String)
    sb = StringBuilder()    
    for i = 1:lastindex(pSet)
        append!(sb, string(getString(pSet[i]),"\n") )
    end
    writeToFile(fileName, String(sb))
end

function fileToSet(fileName:: String) :: Vector{Polynomial}
    read = readFromFile(fileName)
    spl = split(read, "\n")
    polynomialSet = Vector{Polynomial}() 
    for i = 1:lastindex(spl)
        if(length(strip(spl[i]))>1)
            push!(polynomialSet,getPolynomial(spl[i]))
        end
    end
    return polynomialSet
end

function generatePolynomial(degree:: Int, maxCoefficient:: Int, f::Function)
    coefficientVector = Array{Any}(undef, degree +1)
    for i = 1:lastindex(coefficientVector)
        coefficientVector[i] = f(maxCoefficient)
    end
    return Polynomial(coefficientVector)    
end

integerGenerator = max -> (rand(0:max) * ((rand(0:1) == 0) ? -1 : 1))
rationalGenerator = max -> ((rand(0:max)//rand(1:max))  * ((rand(0:1) == 0) ? -1 : 1))
mixedGenerator = max -> ((rand(0:max)// ((rand(0:1) == 0) ? rand(1:max) : 1) )  * ((rand(0:1) == 0) ? -1 : 1))

function createRationalTestSets()  
    count=10
    degree=10
    maxCoefficient=10
    integerSet = getSet(count,degree,maxCoefficient,integerGenerator)
    setToFile(integerSet, "p_int.txt")
    rationalSet = getSet(count,degree,maxCoefficient,rationalGenerator)
    setToFile(rationalSet, "p_rat.txt")
    mixedSet = getSet(count,degree,maxCoefficient,mixedGenerator)
    setToFile(mixedSet, "p_mix.txt")    
end


function generateRandomIrrational(radicandLimit:: Int, indexLimit:: Int)
    radicand = rand(1:radicandLimit)
    index = rand(1:indexLimit)
    return [radicand,index]
end

function generatePolynomial(degree::Int, radicandLimit:: Int, indexLimit:: Int )
    #polynomialSet = Vector{Polynomial}() 
    deg=0
    p= Polynomial(1)
    roots =[]

    while(true)
        root = generateRandomIrrational(radicandLimit,indexLimit)
        deg = deg + root[2]
        deg>degree && break
        p = p * getIrrationalPolynomial(root)
        push!(roots,root)
    end
    println(p)
    println(roots)
    return p,roots
end

function getSet(count:: Int, degree::Int, radicandLimit:: Int, indexLimit:: Int)
    polynomialSet = Vector{Polynomial}()
    rootSet = []
    for i = 1:count
        poly, roots = generatePolynomial(degree,radicandLimit,indexLimit)
        push!(polynomialSet, poly)
        push!(rootSet, roots)
    end
    return polynomialSet, rootSet
end


function createIrrationalTestSets()
    count = 20
    degree = 10
    radicandLimit = 10
    indexLimit = 4
    irrationalSet,rootSet = getSet(count,degree,radicandLimit,indexLimit)
    setToFile(irrationalSet, "p_irrat.txt")
    writeToFile("roots.txt",string("",rootSet))
end

createIrrationalTestSets()