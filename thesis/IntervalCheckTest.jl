using Test

include("IntervalCheck.jl")
include("DataSet.jl")
include("PolynomialUtility.jl")
include("Vincent.jl")
include("Sturm.jl")

#signGenerator = () -> (rand(0:1) == 0) ? -1 : 1
vincentSolver = (polynom) ->  VincentModule.Vincent(polynom)
sturmSolver = (polynom) -> SturmModule.Sturm(polynom)

function checkSet(set::DataSet.TestSet, solver::Function)
    for i= 1:lastindex(set.list)
        intervals =solver(set.list[i].polynom)
        if(!IntervalModule.areIntervalsSorted(intervals)) 
            println("Not sorted intervals: ",intervals)
            return false
        end
        roots = set.list[i].roots
        polynom = set.list[i].polynom
        !PolynomialUtility.isSquareFree(polynom) && println("Not squarefree: ",polynom)
        result = IntervalModule.checkRoots(roots,intervals)
        if (!result[1])
            println("polynom: ",set.list[i].polynom)
            println("roots: ",set.list[i].sRoots)
            println("intervals: ",intervals)
            println(result[2])
            return false
        end
    end
    return true
end

function checkIntervalsCorrect(roots,solver::Function)   
    p=DataSet.getPolynomialwithRoots(roots)   
    intervals= solver(p)  
    if(!IntervalModule.areIntervalsSorted(intervals)) 
        println("Interval not sorted: ",intervals)
        return false
    end
    result= IntervalModule.checkRoots(roots,intervals)
    if (!result[1])
        println(result[2])
    end
    #println(results[2])
    return result[1]    
end

function checkVincent(roots::Set{Vector{T}}) where T<:Number   
   return checkIntervalsCorrect(roots, vincentSolver)
end

function checkSturm(roots::Set{Vector{T}}) where T<:Number   
    return checkIntervalsCorrect(roots, sturmSolver)
 end


 #isPowerInInterval
 @test IntervalModule.isPowerInInterval( -1//1, [-2//1, 0//1])==true
 @test IntervalModule.isPowerInInterval( -2//1, [-2//1, 0//1])==false
 @test IntervalModule.isPowerInInterval( -1//1, [2//1, 0//1])==false
 @test IntervalModule.isPowerInInterval( 1//1, [-2//1, 0//1])==false
 @test IntervalModule.isPowerInInterval( 0//1, [-2//1, 0//1])==false

#isInInterval
@test IntervalModule.isInInterval( [-2//1, 1//2], [-15//10, -14//10])==true
@test IntervalModule.isInInterval( [2//1, 1//2], [-15//10, -14//10])==false
@test IntervalModule.isInInterval( [2//1, 1//2], [15//10, -14//10])==true
@test IntervalModule.isInInterval( [2//1, 1//2], [-15//10, 14//10])==false
@test IntervalModule.isInInterval( [-2//1, 1//2], [-15//10, 14//10])==true
@test IntervalModule.isInInterval( [-2//1, 1//2], [15//10, -14//10])==false
@test IntervalModule.isInInterval( [0//1, 1//1], [15//10, -14//10])==true
@test IntervalModule.isInInterval( [1//1, 1//1], [15//10, -14//10])==true
@test IntervalModule.isInInterval( [-1//1, 1//1], [15//10, -14//10])==true
@test IntervalModule.isInInterval( [-2//1, 1//1], [15//10, -14//10])==false
@test IntervalModule.isInInterval( [2//1, 1//1], [15//10, -14//10])==false

# notOverlapping
@test IntervalModule.areIntervalsSorted([[0, 1], [1, 2], [2, 1//0]]) == true
@test IntervalModule.areIntervalsSorted([[-1//0, 0],[0,0], [0, 1//0]])==true
@test IntervalModule.areIntervalsSorted([[1, 1], [2, 3], [3, 1//0]]) == true
@test IntervalModule.areIntervalsSorted([[-5//1, -1//2], [-1//3, 2], [2, 1//0]]) == true
@test IntervalModule.areIntervalsSorted([[-1//0, -7//2],[-3//1,0], [0, 1//0]])==true
@test IntervalModule.areIntervalsSorted([[1, 1], [1, 2], [2, 1//0]]) == true
@test IntervalModule.areIntervalsSorted([[1, 0], [1, 2], [2, 1//0]]) == false
@test IntervalModule.areIntervalsSorted([[1, 1], [2, 3], [2, 1//0]]) == false
@test IntervalModule.areIntervalsSorted([[0, 1], [1, -2], [2, 1//0]]) == false
@test IntervalModule.areIntervalsSorted([[-1//0, 0],[0,1//10], [0, 1//0]])==false
@test IntervalModule.areIntervalsSorted([[0, 1], [1, 2], [2, 1//0]])==true
@test IntervalModule.areIntervalsSorted([[-1//0, 0],[0,0], [0, 1//0]])==true
@test IntervalModule.areIntervalsSorted([[-1//0, 1//1], [0,0], [0, 1//0]])==false


@test checkSet(DataSet.readSet("t1.txt"),sturmSolver)==true
@test checkSet(DataSet.readSet("t1.txt"),vincentSolver)==true

#getSturmSequence
@test SturmModule.getSturmSequence(Polynomial([1, -7//2, 2, -3]))==
[Polynomial([1//1, - 7//2, 2//1, - 3//1]),Polynomial([-7//2, 4//1, - 9//1]),Polynomial([-20//27, 55//27]),Polynomial([783//242])]


# checkRoots  (checkVincent)
@test checkVincent(  Set([[9//5,1//2],[1,1],[3//2,1]])   )==true 
@test checkVincent( Set([[1//2,1//2],[1//1,1//1],[3//2,1//1]]) )==true 
@test checkVincent( Set([[1//2,1],[-1,1],[3//2,1]]) )==true
@test checkVincent( Set([[5,1//2],[-1,1],[-2,1]]))==true
@test checkVincent( Set([[5,1//2],[-1,1],[1,1]]))==true
@test checkVincent( Set([[5,1//2],[-1,1],[3//2,1]]))==true
@test checkVincent( Set([[5,1//2],[-1,1],[3//2,1],[7,1//2],[1//2,1]]))==true
@test checkVincent( Set([[5,1//2],[-1,1],[3//2,1],[7,1//2],[1//2,1]]))==true
@test checkVincent( Set([[-3//2,1],[5,1//2],[1,1],[3//2,1],[7,1//2],[1//2,1]]))==true
@test checkVincent( Set([[1//2,1],[3//2,1],[2,1],[-3,1],[5,1//2]]))==true
@test checkVincent( Set([[1//2,1],[3//2,1]])) ==true
@test checkVincent( Set([[-3//2,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1] ]))==true
@test checkVincent( Set([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1]]))==true
@test checkVincent( Set([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[87//93,1]]))==true
@test checkVincent( Set([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[23//19,1]]))==true
@test checkVincent( Set([[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[23//19,1]]))==true
@test checkVincent( Set([[-3//2,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1],[7,2] ]))==true
@test checkVincent( Set([[Rational{Int128}(-3//2) ,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1],[7,4] ]))==true

# checkRoots  (checkSturm)
@test checkSturm(  Set([[9//5,1//2],[1,1],[3//2,1]])   )==true 
@test checkSturm( Set([[1//2,1//2],[1//1,1//1],[3//2,1//1]]) )==true 
@test checkSturm( Set([[1//2,1],[-1,1],[3//2,1]]) )==true
@test checkSturm( Set([[5,1//2],[-1,1],[-2,1]]))==true
@test checkSturm( Set([[5,1//2],[-1,1],[1,1]]))==true
@test checkSturm( Set([[5,1//2],[-1,1],[3//2,1]]))==true
@test checkSturm( Set([[Rational{BigInt}(5),1//2],[-1,1],[3//2,1],[7,1//2],[1//2,1]]))==true
@test checkSturm( Set([[Rational{BigInt}(5),1//2],[-1,1],[3//2,1],[7,1//2],[1//2,1]]))==true
@test checkSturm( Set([[Rational{BigInt}(-3//2),1],[5,1//2],[1,1],[3//2,1],[7,1//2],[1//2,1]]))==true
@test checkSturm( Set([[Rational{BigInt}(1//2),1],[3//2,1],[2,1],[-3,1],[5,1//2]]))==true
@test checkSturm( Set([[1//2,1],[3//2,1]])) ==true
@test checkSturm( Set([[Rational{BigInt}(-3//2),1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1] ]))==true
@test checkSturm( Set([[Rational{BigInt}(1),1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1]]))==true
@test checkSturm( Set([[Rational{BigInt}(1),1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[87//93,1]]))==true
@test checkSturm( Set([[Rational{BigInt}(1),1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[23//19,1]]))==true
@test checkSturm( Set([[Rational{BigInt}(1),1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[23//19,1]]))==true
@test checkSturm( Set([[Rational{BigInt}(-3)//2,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1],[7,2] ]))==true
@test checkSturm( Set([[Rational{BigInt}(-3//2) ,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1],[7,4] ]))==true