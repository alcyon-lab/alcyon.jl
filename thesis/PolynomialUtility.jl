module PolynomialUtility
using Polynomials

# TODO
# A method for square free factorization
# A method to check whether zero is a root and divideX

""" 
Compute the count of sign changes over the coefficients of polynomial
"""
  function signCount(polynom::Polynomial)
      prevSign = sign(polynom[0])
      count = 0
      for i = 1:lastindex(polynom)
          if(polynom[i] != 0)
              if(prevSign * sign(polynom[i]) < 0)
                  count = count + 1
              end
              prevSign = sign(polynom[i])
          end
      end
      return count
  end
  """ 
Gives the leading coefficient of polynomial
"""
  function leading(polynom::Polynomial)
      return polynom[lastindex(polynom)]
  end
  """ 
Divides polynomial to (x-a) and gives the quotient and the remainder
"""
  function syntheticDivision(polynom::Polynomial,a)
      degree = length(polynom)
      T2 = Rational{BigInt}
      coefficientVector = Vector{T2}(undef, degree-1)
      coefficientVector[degree-1] = leading(polynom)
      for i = degree-2:-1:1     
          coefficientVector[i] = coefficientVector[i+1]*a+polynom[i]          
      end

        remainder = coefficientVector[1] * a + polynom[0]

      
      quotient = Polynomial(coefficientVector)
      return quotient,remainder
  end
  """
Divides polynomial to divisor and return minus of remiander polynomial
"""
function minusRemainder(polynom::Polynomial, divisor::Polynomial)
    rem=Polynomial(polynom)
    dif=length(rem)-length(divisor)
    step=1
    while(dif>=0)
        rate=leading(rem)/leading(divisor)
        minp=rate*Polynomial([0,1])^(dif)
        rem=rem-minp *divisor
        dif=length(rem)-length(divisor)
        step= step +1
    end
    return -rem
end
  """
divides polynomial by X assuming constant coefficient is zero
"""
function divideX(polynom::Polynomial)
  coefficientVector=deepcopy(coeffs(polynom))
  popfirst!(coefficientVector)
  return Polynomial(coefficientVector)
end

  """ 
Calculates p(x+a)
    """
  function transformation(polynom::Polynomial,a)
      degree = length(polynom)
      T2 = Rational
      coefficientVector = Vector{T2}(undef, degree)
      quotient = polynom
      for i = degree:-1:2
          quotient,rem = syntheticDivision(quotient, a)
          coefficientVector[degree+1-i] = rem
      end
      coefficientVector[degree]=quotient[0]
      return Polynomial(coefficientVector)
  end
  """ 
Calculates p(1/x)
"""
  function revPolynomial(polynom::Polynomial)
      return Polynomial(reverse(coeffs(polynom)))
  end
  """ 
Calculates p(1/(x+a))
"""
  function revTransformation(polynom::Polynomial,a)
      return transformation(revPolynomial(polynom),a)
  end
  """ 
Calculates p(-x)
"""
  function minusPolynomial(polynom::Polynomial)
      coefficients = coeffs(polynom)
      T = typeof(coefficients[1])
      minusPolynomCoeffs = Vector{T}(undef, length(coefficients))
      for i = 1:lastindex(coefficients)
          minusPolynomCoeffs[i] = (-1)^(i+1) * coefficients[i]
      end
      return Polynomial(minusPolynomCoeffs)
  end
  """ 
  Calculates lower bound (reciprocal of reverse polynomial upper bound) 
  """
    function PLB(polynom::Polynomial)
        revPoly = revPolynomial(polynom)
        return 1 // PUB(revPoly)
    end
    """ 
    Calculates upper bound (Cauchy) 
    """
    function PUB(polynom::Polynomial)
        coefficients = coeffs(polynom)
        lead = leading(polynom)
        maxValue = 0
        for i = 1:lastindex(coefficients)
            rate = abs(coefficients[i]//lead)
            if(maxValue < rate)
                maxValue = rate
            end
        end
        return maxValue + 1
    end

end # module 
    
