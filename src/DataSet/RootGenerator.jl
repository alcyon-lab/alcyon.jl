module RootGenerator
T=BigInt

signGenerator = () -> (rand(0:1) == 0) ? -1 : 1
integerGenerator = (max,min=1) -> T(rand(min:max))


rootToString = (root::Vector) -> string("(",root[1],")^(",root[2],")")
RegexRational=r"[+-]?\d+[//]+\d+"
isRational = (str::AbstractString) -> occursin(RegexRational, str)
parseRational = (str::AbstractString) -> (spl= split(string(match(RegexRational,str).match),"//"); return parseInteger(spl[1]) // parseInteger(spl[2])) 
parseInteger = (str::AbstractString) ->  parse(T, strip(str))




function tryAddToSet(set, rootBase, rootDegree)
    for (i, item) in enumerate(set)
        itemDegree = denominator(item[2])            
        itemBase = item[1]
        if (itemBase ^ rootDegree== rootBase ^ itemDegree)   
            return false
        end        
    end
    push!(set, [rootBase, 1//rootDegree])
    return true
end

function generateUniqueRoots(degree::Int, numBound:: Int, denBound:: Int , indexBound::Int)
    if(degree<2)
        throw(DomainError("Degree must be 3 or more"))
    elseif(numBound<1 || denBound<1 || indexBound<1) 
        throw(DomainError("Bounds must be 2 or more"))
    elseif(numBound<degree-1)
        #throw(DomainError("Numerator bound must be larger than degree-1"))
    end
    totalDegree=0
    remainingIndexBound = indexBound
    roots =Set{Vector{Rational}}()
    while(true)
        randomInt = integerGenerator(numBound)
        if(denBound==1)
            #Integer
            rootBase = randomInt
        else
            #Rational
            rootBase = randomInt // integerGenerator(denBound)
        end
        rootDegree = integerGenerator(remainingIndexBound)      
        if(rootDegree==1)
            rootBase = signGenerator() * rootBase
        end           
        if(tryAddToSet(roots, rootBase, rootDegree))
            totalDegree = totalDegree + rootDegree
            (totalDegree >= degree) && break
            (degree - totalDegree < remainingIndexBound) && (remainingIndexBound = degree - totalDegree ) 
        end       
    end
    return roots
end

end