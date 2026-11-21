# h sabri, the RootIsolation branch of alcyon-lab (https://gitlab.com/alcyon-lab/alcyon.jl, branch
# RootIsolation), src/DataSet/RootGenerator.jl.
module RootGenerator
T=BigInt

signGenerator = () -> (rand(0:1) == 0) ? -1 : 1
integerGenerator = (max,min=1) -> T(rand(min:max))


function tryAddToSet(set, rootBase, rootDegree)
    for (i, item) in enumerate(set)
        itemDegree = item[2]           
        itemBase = item[1]
        if (itemBase ^ rootDegree== rootBase ^ itemDegree)   
            return false
        end        
    end
    push!(set, [rootBase, rootDegree])
    return true
end

function generateRationalRoots(degree, numBound, dummy)
    roots =Set()
    totalDegree = 0
    counter = 0
    while(totalDegree < degree)
        randomNum = signGenerator() * integerGenerator(numBound)
        randomDen = signGenerator() * integerGenerator(numBound,2) 
        rat = randomNum // randomDen 
        if( (denominator(rat)!=1) &&  !(rat in roots))
            totalDegree = totalDegree+1
            push!(roots,rat)
        end  
        counter =counter + 1  
        if(counter>degree*100)
            println(roots)
            throw(ErrorException("Cannot find unique roots (degree: $degree bound:$numBound)"))
        end          
    end
    return roots
end
function generateIntegerRoots(degree, numBound, dummy)
    roots =Set{BigInt}()
    totalDegree = 0
    counter = 0
    while(totalDegree < degree)
        randomInt = signGenerator() * integerGenerator(numBound)
        if(!(randomInt in roots))
            totalDegree = totalDegree+1
            push!(roots,randomInt)
        end  
        counter =counter + 1  
        if(counter>degree*100)
            println(roots)
            throw(ErrorException("Cannot find unique roots (degree: $degree bound:$numBound)"))
        end          
    end
    return roots
end
function generateComplexRoots(halfDegree, numBound)
    complexRootSet=Set()
    deg =0
    while(deg<halfDegree*2)
        coefficientReal = signGenerator() * integerGenerator(numBound, 1)
        coefficientImg = integerGenerator(numBound, 1)
        if([coefficientReal, coefficientImg] in complexRootSet)
            continue
        else
            push!(complexRootSet,[coefficientReal, coefficientImg])
            deg= deg+2
        end
    end
    return complexRootSet
end

function generateIrrationalRoots(degree::Int, numBound, indexBound)
    if(degree<2)
        throw(DomainError("Degree must be 3 or more"))
    elseif(numBound<1 || indexBound<1) 
        throw(DomainError("Bounds must be 2 or more"))
    elseif(numBound<degree-1)
        #throw(DomainError("Numerator bound must be larger than degree-1"))
    end
    totalDegree=0
    remainingIndexBound = indexBound
    if degree<remainingIndexBound
        remainingIndexBound=degree
    end
    roots =Set()
    counter = 0
    while(true)
        rootBase = integerGenerator(numBound)
        if(remainingIndexBound<4)
            rootDegree = remainingIndexBound
        else
            rootDegree = integerGenerator(remainingIndexBound,2)
        end
        rval =  rootBase^(1/rootDegree)
        if(floor(rval)==rval )  
            #println(roots)
            #println("omit integer rb: $rootBase rd: $rootDegree") 
        elseif(degree == totalDegree + rootDegree + 1)
            #println(roots)
            #println("omit one one degree left rb: $rootBase rd: $rootDegree") 
        elseif(tryAddToSet(roots, rootBase, rootDegree))
            totalDegree = totalDegree + rootDegree
            if(totalDegree == degree)
                break
            elseif(totalDegree>degree)
                println(roots)
                throw(ErrorException("Irrationl degree exceeded (degree: $degree bound:$numBound)"))
            end            
            (degree - totalDegree < remainingIndexBound) && (remainingIndexBound = degree - totalDegree ) 
        end  
        counter =counter+1
        if(counter>100* degree) 
            println(roots)
            throw(ErrorException("Cannot find unique roots (degree: $degree bound:$numBound)"))
        end   
    end
    return roots
end

end