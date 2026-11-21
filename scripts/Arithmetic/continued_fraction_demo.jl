# Demo of the continued-fraction arithmetic of alcyon.Arithmetic (not loaded).
# h sabri, RootIsolation: the trailing demo of src/AlgebraicNumbers/AlgebraicNumber.jl (alcyon-lab
# RootIsolation branch; CFRationalOperationDemo in the newer hsabri75/rootisolation version),
# which ran when the file was loaded. Moved here in consolidation step 2 (2026).
#
#   test/jl.sh --project=. packages/Arithmetic/scripts/continued_fraction_demo.jl

using alcyon
const AlgebraicNumber = alcyon.Arithmetic

function printDetailed(cf, prefix="")
  print("$prefix$(cf.convergents)  =  $(AlgebraicNumber.to_rational(cf)) \n")
end

function CFOperationDemo(rat1, rat2, operation)
  num1 = numerator(rat1)
  den1 = denominator(rat1)
  num2 = numerator(rat2)
  den2 = denominator(rat2)
  cf1 = AlgebraicNumber.ContinuedFraction(num1, den1)
  cf2 = AlgebraicNumber.ContinuedFraction(num2, den2)
  cfResult = operation(cf1, cf2)
  ratResult = operation(rat1, rat2)
  printDetailed(cf1, "cf1:\t")
  printDetailed(cf2, "cf2:\t")
  printDetailed(cfResult, "Result of cf operation:\t")
  println("Result of rational operation:\t$(ratResult)")
end

CFOperationDemo(528 // 173, 426 // 13, (x, y) -> (x + y))
