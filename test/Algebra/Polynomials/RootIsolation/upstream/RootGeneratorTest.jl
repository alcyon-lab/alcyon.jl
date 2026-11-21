# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation),
# julia/Test/RootGeneratorTest.jl (run by ../runtests.jl).
using Test


include("../../../../../data/rootisolation/generators/RootGenerator.jl")


testRoot(item, num, den, index) = (numerator(item[1]) <= num) && (denominator(item[1]) <= den) && (numerator(item[2]) == 1) && (denominator(item[2]) <= index)

function testArray(vec, size, tester)
    #=
    if((length(vec)!=size))
        println("vector size error. vec: $(length(vec)) size:$(size) ")
        return false
    end =#
    totalDegree = 0
    for i = 1:lastindex(vec)
        if (!tester(vec[i]))
            println("$(i)th element $(vec[i])")
            return false
        end
        totalDegree = totalDegree + denominator(vec[i][2])
    end
    if (totalDegree != size)
        println("vector size error. vec: $(totalDegree) size:$(size) ")
        return false
    end
    return true
end



@test RootGenerator.tryAddToSet(Set([[1 // 1, 1]]), 1, 1) == false
@test RootGenerator.tryAddToSet(Set([[1 // 1, 1]]), 1, 3) == false
@test RootGenerator.tryAddToSet(Set([[2 // 1, 1]]), 4, 2) == false
@test RootGenerator.tryAddToSet(Set([[-2 // 1, 1]]), 4, 2) == false
@test RootGenerator.tryAddToSet(Set([[4 // 1, 2]]), 2, 1) == false
@test RootGenerator.tryAddToSet(Set([[2 // 1, 2]]), -2, 2) == false
@test RootGenerator.tryAddToSet(Set([[27 // 1, 3]]), 9, 2) == false
@test RootGenerator.tryAddToSet(Set([[27 // 8, 3]]), 9 // 4, 2) == false
@test RootGenerator.tryAddToSet(Set([[3 // 1, 2]]), 9, 4) == false

@test RootGenerator.tryAddToSet(Set([[1 // 1, 1]]), -1, 1) == true
@test RootGenerator.tryAddToSet(Set([[1 // 1, 1]]), -2, 1) == true
@test RootGenerator.tryAddToSet(Set([[3 // 1, 1]]), -3, 1) == true
@test RootGenerator.tryAddToSet(Set([[3 // 1, 1]]), 3, 2) == true
@test RootGenerator.tryAddToSet(Set([[3 // 1, 1]]), 3, 2) == true


