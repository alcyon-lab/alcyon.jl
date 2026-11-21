# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation),
# julia/Test/IntervalCheckTest.jl (run by ../runtests.jl).
using Test
using Polynomials
using Oscar

import alcyon; const PolynomialUtility = alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility  # consolidation step 2: was include("../src/PolynomialUtility/PolynomialUtility.jl")
include("../../../../../benchmarks/Algebra/Polynomials/RootIsolation/correctness/OscarIntervalCheck.jl")
include("../../../../../data/rootisolation/generators/DataSet.jl")
include("../../../../../data/rootisolation/generators/PolynomialWithRoots.jl")
import alcyon; const VincentModule = alcyon.Algebra.Polynomials.RootIsolation.VincentModule  # consolidation step 2: was include("../src/Vincent/Vincent.jl")
import alcyon; const SturmModule = alcyon.Algebra.Polynomials.RootIsolation.SturmModule  # consolidation step 2: was include("../src/Sturm/Sturm.jl")

#compare
@test OscarInterval.compare(1, 1) == 0
@test OscarInterval.compare(0, 0) == 0
@test OscarInterval.compare(-1, -1) == 0
@test OscarInterval.compare(5, 5) == 0
@test OscarInterval.compare(-3, -3) == 0
@test OscarInterval.compare(-7 // 3, -7 // 3) == 0
@test OscarInterval.compare(7 // 3, 7 // 3) == 0
@test OscarInterval.compare(1, 7 // 3) == -1
@test OscarInterval.compare(7 // 3, 1) == 1
@test OscarInterval.compare(7 // 3, -1) == 1
@test OscarInterval.compare(-7 // 3, 1) == -1
@test OscarInterval.compare(5, -5) == 1
@test OscarInterval.compare(-5, 5) == -1

# isInInterval
@test OscarInterval.isInInterval(-sqrt(2), [-15 // 10, -14 // 10]) == true
@test OscarInterval.isInInterval(sqrt(2), [-15 // 10, -14 // 10]) == false
@test OscarInterval.isInInterval(sqrt(2), [15 // 10, -14 // 10]) == true
@test OscarInterval.isInInterval(sqrt(2), [-15 // 10, 14 // 10]) == false
@test OscarInterval.isInInterval(-sqrt(2), [-15 // 10, 14 // 10]) == true
@test OscarInterval.isInInterval(-sqrt(2), [15 // 10, -14 // 10]) == false
@test OscarInterval.isInInterval(0, [15 // 10, -14 // 10]) == true
@test OscarInterval.isInInterval(1, [15 // 10, -14 // 10]) == true
@test OscarInterval.isInInterval(-1, [15 // 10, -14 // 10]) == true
@test OscarInterval.isInInterval(-2, [15 // 10, -14 // 10]) == false
@test OscarInterval.isInInterval(2, [15 // 10, -14 // 10]) == false

# areIntervalsSorted
@test OscarInterval.areIntervalsSorted([[0, 1], [1, 2], [2, 1 // 0]]) == true
@test OscarInterval.areIntervalsSorted([[-1 // 0, 0], [0, 0], [0, 1 // 0]]) == true
@test OscarInterval.areIntervalsSorted([[1, 1], [2, 3], [3, 1 // 0]]) == true
@test OscarInterval.areIntervalsSorted([[-5 // 1, -1 // 2], [-1 // 3, 2], [2, 1 // 0]]) == true
@test OscarInterval.areIntervalsSorted([[-1 // 0, -7 // 2], [-3 // 1, 0], [0, 1 // 0]]) == true
@test OscarInterval.areIntervalsSorted([[1, 1], [1, 2], [2, 1 // 0]]) == true
@test OscarInterval.areIntervalsSorted([[1, 0], [1, 2], [2, 1 // 0]]) == false
@test OscarInterval.areIntervalsSorted([[1, 1], [2, 3], [2, 1 // 0]]) == false
@test OscarInterval.areIntervalsSorted([[0, 1], [1, -2], [2, 1 // 0]]) == false
@test OscarInterval.areIntervalsSorted([[-1 // 0, 0], [0, 1 // 10], [0, 1 // 0]]) == false
@test OscarInterval.areIntervalsSorted([[0, 1], [1, 2], [2, 1 // 0]]) == true
@test OscarInterval.areIntervalsSorted([[-1 // 0, 0], [0, 0], [0, 1 // 0]]) == true
@test OscarInterval.areIntervalsSorted([[-1 // 0, 1 // 1], [0, 0], [0, 1 // 0]]) == false

# checkOscarRoots
function getSqrt2()
    R, x = PolynomialRing(ZZ, "x")
    oscarPoly = R([-2, 0, 1])
    return Oscar.roots(oscarPoly, QQBar)
end

#checkOscarRoots checkRootsCorrect
@test OscarInterval.checkOscarRoots(getSqrt2(), [[-1 // 0, 0], [0, 1 // 0]])[1] == true
@test OscarInterval.checkOscarRoots(getSqrt2(), [[-1 // 0, 1], [1, 1 // 0]])[1] == true
@test OscarInterval.checkOscarRoots(getSqrt2(), [[-2, 1], [1, 2]])[1] == true
@test OscarInterval.checkOscarRoots(getSqrt2(), [[-15 // 10, -14 // 10], [14 // 10, 15 // 10]])[1] == true

@test OscarInterval.checkOscarRoots(getSqrt2(), [[2, 1]])[1] == false
@test OscarInterval.checkOscarRoots(getSqrt2(), [[-2, 1]])[1] == false
@test OscarInterval.checkOscarRoots(getSqrt2(), [[-2, 2], [-2, 2]])[1] == false

@test OscarInterval.checkOscarRoots(getSqrt2(), [[-1 // 0, 1], [-2, 1 // 0]])[1] == true
@test OscarInterval.checkOscarRoots(getSqrt2(), [[1, 2], [-2, -1]])[1] == true

