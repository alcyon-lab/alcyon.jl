using Test


include("../src/DataSet/RootGenerator.jl")


testRoot(item, num, den, index) =  (numerator(item[1])<=num) && (denominator(item[1])<=den) && (numerator(item[2])==1) && (denominator(item[2])<=index)

function testArray(vec, size, tester)
    #=
    if((length(vec)!=size))
        println("vector size error. vec: $(length(vec)) size:$(size) ")
        return false
    end =#
    totalDegree=0
    for i=1:lastindex(vec)
        if(!tester(vec[i]))
            println("$(i)th element $(vec[i])")
            return false
        end
        totalDegree = totalDegree + denominator(vec[i][2])
    end
    if(totalDegree != size)
        println("vector size error. vec: $(totalDegree) size:$(size) ")
        return false
    end
    return true
end



@test RootGenerator.tryAddToSet(Set([[1//1,1//1]]), 1, 1)==false
@test RootGenerator.tryAddToSet(Set([[1//1,1//1]]), 1, 3)==false
@test RootGenerator.tryAddToSet(Set([[2//1,1//1]]), 4, 2)==false
@test RootGenerator.tryAddToSet(Set([[-2//1,1//1]]), 4, 2)==false
@test RootGenerator.tryAddToSet(Set([[4//1,1//2]]), 2, 1)==false
@test RootGenerator.tryAddToSet(Set([[2//1,1//2]]), -2, 2)==false
@test RootGenerator.tryAddToSet(Set([[27//1,1//3]]), 9, 2)==false
@test RootGenerator.tryAddToSet(Set([[27//8,1//3]]), 9//4, 2)==false
@test RootGenerator.tryAddToSet(Set([[3//1,1//2]]), 9, 4)==false

@test RootGenerator.tryAddToSet(Set([[1//1,1//1]]), -1, 1)==true
@test RootGenerator.tryAddToSet(Set([[1//1,1//1]]), -2, 1)==true
@test RootGenerator.tryAddToSet(Set([[3//1,1//1]]), -3, 1)==true
@test RootGenerator.tryAddToSet(Set([[3//1,1//1]]), 3, 2)==true
@test RootGenerator.tryAddToSet(Set([[3//1,1//1]]), 3, 2)==true


@test length(RootGenerator.generateUniqueRoots(5,100,1,1)) == 5
@test length(RootGenerator.generateUniqueRoots(3,100,1,1)) == 3
@test length(RootGenerator.generateUniqueRoots(2,1,1,1)) == 2
@test_throws DomainError RootGenerator.generateUniqueRoots(1,1,1,1)
@test_throws DomainError RootGenerator.generateUniqueRoots(2,0,1,1)
@test_throws DomainError RootGenerator.generateUniqueRoots(2,1,0,1)
@test_throws DomainError RootGenerator.generateUniqueRoots(2,1,1,0)
@test ([1//1,1//1]) in RootGenerator.generateUniqueRoots(2,1,1,1)
@test ([-1//1,1//1]) in RootGenerator.generateUniqueRoots(2,1,1,1)


@test testArray(collect(RootGenerator.generateUniqueRoots(10,10,10,1)), 10, (item -> testRoot(item,10,10,1)))==true
@test testArray(collect(RootGenerator.generateUniqueRoots(10,50,1,1)), 10, (item -> testRoot(item,50,1,1)))==true
@test testArray(collect(RootGenerator.generateUniqueRoots(10,10,1,1)), 10, (item -> testRoot(item,10,1,1)))==true
@test testArray(collect(RootGenerator.generateUniqueRoots(20,30,1,1)), 20, (item -> testRoot(item,30,1,1)))==true
@test testArray(collect(RootGenerator.generateUniqueRoots(20,30,20,5)), 20, (item -> testRoot(item,30,20,5)))==true
@test testArray(collect(RootGenerator.generateUniqueRoots(50,50,50,10)), 50, (item -> testRoot(item,50,50,10)))==true
@test testArray(collect(RootGenerator.generateUniqueRoots(5,5,5,2)), 5, (item -> testRoot(item,5,5,2)))==true
@test testArray(collect(RootGenerator.generateUniqueRoots(5,5,1,2)), 5, (item -> testRoot(item,5,1,2)))==true