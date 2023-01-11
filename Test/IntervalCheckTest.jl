using Test
using Polynomials

include("../src/PolynomialUtility/PolynomialUtility.jl")
include("../src/IntervalCheck/IntervalCheck.jl")
include("../src/DataSet/DataSet.jl")
include("../src/DataSet/PolynomialWithRoots.jl")
include("../src/Vincent/Vincent.jl")
include("../src/Sturm/Sturm.jl")




#@test checkVincent(Set([[Rational{BigInt}(5),1//2],[-1,1],[3//2,1],[7,1//2],[1//2,1]]))==true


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


read="{-7290//7, 1603719//196, -9253683//392, 26366355//784, -40946013//1568, 17988307//1568, -4558195//1568, 658167//1568, -1793//56, 1//1
(2//7)^(1//1), (7//1)^(1//1), (3//1)^(1//1), (6//1)^(1//1), (6//7)^(1//1), (3//4)^(1//1), (9//8)^(1//1), (8//1)^(1//1), (5//1)^(1//1)}

{2592//25, -30132//25, 131656//25, -1175221//100, 13598801//900, -42464407//3600, 20460701//3600, -6025939//3600, 1042103//3600, -9601//360, 1//1
(2//1)^(1//1), (1//1)^(1//1), (4//9)^(1//1), (9//10)^(1//1), (3//1)^(1//1), (6//1)^(1//1), (4//1)^(1//1), (9//8)^(1//1), (8//1)^(1//1), (1//5)^(1//1)}

{42//1, -1314//5, 578839//840, -103223//105, 4967//6, -174899//420, 100861//840, -7433//420, 1//1
(5//7)^(1//1), (3//2)^(1//1), (1//1)^(1//1), (7//1)^(1//1), (3//4)^(1//1), (4//1)^(1//1), (4//3)^(1//1), (7//5)^(1//1)}

{179200//243, -8682880//729, 44345632//729, -98830552//729, 106717498//729, -61748617//729, 20544349//729, -1348346//243, 51568//81, -353//9, 1//1
(1//3)^(1//1), (10//1)^(1//1), (4//9)^(1//1), (7//1)^(1//1), (3//1)^(1//1), (1//9)^(1//1), (4//1)^(1//1), (4//3)^(1//1), (8//1)^(1//1), (5//1)^(1//1)}

{165375//16, -1895775//32, 8813685//64, -66674167//384, 25466219//192, -24775349//384, 1950535//96, -98387//24, 12181//24, -835//24, 1//1
(10//1)^(1//1), (1//2)^(1//1), (7//2)^(1//1), (2//1)^(1//1), (3//1)^(1//1), (6//1)^(1//1), (5//2)^(1//1), (7//6)^(1//1), (9//8)^(1//1), (5//1)^(1//1)}

{784//5, -24458//15, 10427//2, -144437//20, 98059//20, -34071//20, 1239//4, -421//15, 1//1
(1//2)^(1//1), (8//1)^(1//1), (1//1)^(1//1), (7//1)^(1//1), (6//1)^(1//1), (4//1)^(1//1), (1//6)^(1//1), (7//5)^(1//1)}

{-1512//5, 13983//5, -199601//20, 528337//30, -3995621//240, 2076431//240, -597653//240, 94049//240, -3769//120, 1//1
(1//3)^(1//1), (7//10)^(1//1), (2//1)^(1//1), (1//1)^(1//1), (3//8)^(1//1), (6//1)^(1//1), (9//1)^(1//1), (4//1)^(1//1), (8//1)^(1//1)}

{14175//16, -156825//32, 332709//32, -349381//32, 197385//32, -31021//16, 2677//8, -117//4, 1//1
(10//1)^(1//1), (1//2)^(1//1), (1//1)^(1//1), (7//1)^(1//1), (9//2)^(1//1), (5//2)^(1//1), (3//1)^(1//1), (3//4)^(1//1)}

{3024//25, -20646//25, 100533//50, -61453//25, 67963//40, -137753//200, 16093//100, -199//10, 1//1
(2//1)^(1//1), (7//2)^(1//1), (1//1)^(1//1), (3//2)^(1//1), (6//1)^(1//1), (8//5)^(1//1), (4//1)^(1//1), (3//10)^(1//1)}

{-1600//1, 6440//1, -83132//9, 18406//3, -18617//9, 1079//3, -275//9, 1//1
(10//1)^(1//1), (2//1)^(1//1), (1//1)^(1//1), (3//1)^(1//1), (6//1)^(1//1), (8//1)^(1//1), (5//9)^(1//1)}"

function checkSetCorrect(set::DataSet.TestSet, solver::Function)
    for i= 1:lastindex(set.list)
        if(!IntervalModule.checkRootsCorrect(set.list[i].polynom, set.list[i].roots, solver))  
            return false
        end      
    end
    return true    
end


#println(pwd())
@test checkSetCorrect(DataSet.getSet(read), IntervalModule.sturmSolver)==true
@test checkSetCorrect(DataSet.getSet(read), IntervalModule.vincentSolver)==true

#getSturmSequence
@test SturmModule.getSturmSequence(Polynomial([1, -7//2, 2, -3]))==
[Polynomial([1//1, - 7//2, 2//1, - 3//1]),Polynomial([-7//2, 4//1, - 9//1]),Polynomial([-20//27, 55//27]),Polynomial([783//242])]


function checkVincent(roots) 
    return IntervalModule.checkRootsCorrect(PolynomialWithRoots.getPolynomialwithRoots(roots),roots, IntervalModule.vincentSolver)
 end 

# checkRoots  (checkVincent)
@test checkVincent( Set([[9//5,1//2],[1,1],[3//2,1]])  )==true 
@test checkVincent( Set([[1//2,1//2],[1//1,1//1],[3//2,1//1]]) )==true 
@test checkVincent( Set([[1//2,1],[-1,1],[3//2,1]]) )==true
@test checkVincent( Set([[5,1//2],[-1,1],[-2,1]]))==true
@test checkVincent( Set([[5,1//2],[-1,1],[1,1]]))==true
@test checkVincent( Set([[5,1//2],[-1,1],[3//2,1]]))==true
@test checkVincent( Set([[Rational{BigInt}(5),1//2],[-1,1],[3//2,1],[7,1//2],[1//2,1]]))==true

#@test checkVincent( Set([[5,1//2],[-1,1],[3//2,1],[7,1//2],[1//2,1]]))==true

@test checkVincent( Set([[Rational{BigInt}(5),1//2],[-1,1],[3//2,1],[7,1//2],[1//2,1]]))==true
@test checkVincent( Set([[Rational{BigInt}(-3//2),1],[5,1//2],[1,1],[3//2,1],[7,1//2],[1//2,1]]))==true
@test checkVincent( Set([[Rational{BigInt}(1//2),1],[3//2,1],[2,1],[-3,1],[5,1//2]]))==true
@test checkVincent( Set([[1//2,1],[3//2,1]])) ==true
@test checkVincent( Set([[Rational{BigInt}(-3//2),1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1] ]))==true
@test checkVincent( Set([[Rational{BigInt}(1),1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1]]))==true
@test checkVincent( Set([[Rational{BigInt}(1),1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[87//93,1]]))==true
@test checkVincent( Set([[Rational{BigInt}(1),1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[23//19,1]]))==true
@test checkVincent( Set([[Rational{BigInt}(1),1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[1//8,1],[5//3,1],[2,1],[23//19,1]]))==true
@test checkVincent( Set([[Rational{BigInt}(-3//2),1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1],[7,2] ]))==true
@test checkVincent( Set([[Rational{BigInt}(-3//2) ,1],[1,1],[3//2,1],[1//2,1],[3//7,1],[1//4,1],[1//5,1],[-1//1,1],[-2,1],[-1//2,1],[-3//7,1],[23//19,1],[23//20,1],[7,4] ]))==true

function checkSturm(roots)   
    return IntervalModule.checkRootsCorrect(PolynomialWithRoots.getPolynomialwithRoots(roots),roots, IntervalModule.sturmSolver)
 end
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
