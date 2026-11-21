# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation), julia/Test/DataSetTest.jl (run
# by ../runtests.jl).
using Test
using Polynomials

include("../../../../../data/rootisolation/generators/DataSet.jl")

# isRational
@test DataSet.isRational("1") == false
@test DataSet.isRational("-2") == false
@test DataSet.isRational("75") == false
@test DataSet.isRational("75/4") == false
@test DataSet.isRational("75///4") == false
@test DataSet.isRational(" 75//4") == true
@test DataSet.isRational("-75//4") == true
@test DataSet.isRational("4//1") == true
@test DataSet.isRational("-4//1") == true

# isinteger
@test DataSet.isInteger("1") == true
@test DataSet.isInteger("756") == true
@test DataSet.isInteger("-32") == true
@test DataSet.isInteger("+27") == true
@test DataSet.isInteger("756  ") == true
@test DataSet.isInteger("-32   ") == true
@test DataSet.isInteger("+27 ") == true
@test DataSet.isInteger("   756") == true
@test DataSet.isInteger(" -32") == true
@test DataSet.isInteger("  +27") == true
@test DataSet.isInteger("1.7") == false
@test DataSet.isInteger("1/7") == false
@test DataSet.isInteger("1//7") == false
@test DataSet.isInteger("1 7") == false
@test DataSet.isInteger("1+7") == false
@test DataSet.isInteger("1-7") == false


#parseInteger
@test DataSet.parseInteger("1") == 1
@test DataSet.parseInteger("756") == 756
@test DataSet.parseInteger("-32") == -32
@test DataSet.parseInteger("+27") == 27
@test DataSet.parseInteger("756  ") == 756
@test DataSet.parseInteger("-32   ") == -32
@test DataSet.parseInteger("+27 ") == 27
@test DataSet.parseInteger("   756") == 756
@test DataSet.parseInteger(" -32") == -32
@test DataSet.parseInteger("  +27") == 27

# parseRational
@test DataSet.parseRational(" 75//4") == 75 // 4
@test DataSet.parseRational("-75//4") == -75 // 4
@test DataSet.parseRational("4//1") == 4
@test DataSet.parseRational("-4//1") == -4

# parseCoefficient
@test DataSet.parseCoefficient("1") == 1
@test DataSet.parseCoefficient("1//7") == 1 // 7
@test DataSet.parseCoefficient("-1//7") == -1 // 7
@test DataSet.parseCoefficient("3//1") == 3


# parsePolynomial
@test DataSet.parsePolynomial("1,2,3") == [1, 2, 3]
@test DataSet.parsePolynomial("1,2//7,3") == [1 // 1, 2 // 7, 3 // 1]
@test DataSet.parsePolynomial("1,-2//7,3") == [1 // 1, -2 // 7, 3 // 1]
@test DataSet.parsePolynomial(" 1//7289,-2//7,-3 ") == [1 // 7289, -2 // 7, -3 // 1]


