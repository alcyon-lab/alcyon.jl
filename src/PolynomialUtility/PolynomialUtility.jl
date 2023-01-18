module PolynomialUtility
using Polynomials

# TODO
# A method for square free factorization
# A method to check whether zero is a root and divideX

function signCount(vector)
  prevSign = sign(vector[1])
  count = 0
  for i = 2:lastindex(vector)
      if(vector[i] != 0)
          if(prevSign * sign(vector[i]) < 0)
              count = count + 1
          end
          prevSign = sign(vector[i])
      end
  end
  return count

end
  


""" 
Compute the count of sign changes over the coefficients of polynomial
"""
  function signCountOld(polynom::Polynomial)
    return signCountVector(coeffs(polynom))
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
        rate=leading(rem)//leading(divisor)
        if(denominator(rate)==1)
          rate= numerator(rate)
        end
        minp=rate*Polynomial([0,1])^(dif)
        rem=rem-minp *divisor
        dif=length(rem)-length(divisor)
        step= step +1
    end
    return -rem
end

function isSquareFree(polynom:: Polynomial)
  return toMonic(gcd(polynom, derivative(polynom)))== Polynomial(1//1)
end

function squareFreeFactorization(polynom:: Polynomial)
  commonFactor = gcd(polynom, derivative(polynom))
  q,r =divide(polynom,commonFactor)
  return q
end

function toMonic(polynom:: Polynomial)
  return polynom * (1//leading(polynom))
end


function gcd(polynom1:: Polynomial, polynom2::Polynomial)
  if(length(polynom1)>=length(polynom2))
    p1=polynom1
    p2=polynom2
  else
    p1=polynom2
    p2=polynom1
  end  
  while(true)
    quotient, remainder = divide(p1,p2)
    if(remainder==Polynomial(0//1))
      return p2
    end
    p1=p2
    p2=remainder    
  end  
end

"""
Long division
"""
function divide(dividend:: Polynomial, divisor:: Polynomial)
  if(length(dividend)<length(divisor))
    #println("Degree of divisor must be les than dividend")
    return
  end
  quotient = Polynomial([0])
  deg = length(dividend) - length(divisor) +1
  counter=0
  while(deg>0)
    cf = zeros(Rational,deg) 
    #try
      cf[deg] = leading(dividend) / leading(divisor)
    #catch
    #  println("****************EXCEPTION CAUGTH*****************************")
    #  return
    #end
    
    pTerms =Polynomial(cf)
    quotient = quotient + pTerms
    dividend = dividend-divisor*pTerms
    dividend == Polynomial(0//1) && break
    deg = length(dividend) - length(divisor) + 1 
    counter= counter+2
  end
  remainder = dividend
  return quotient, remainder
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
  @inline function Kioustelidis_Float(poly:: Polynomial)   
    maxValue = BigFloat(0)
    polynom = PolynomialUtility.toMonic(poly)
    n = length(polynom)-1
    for k = 1: n
      fnk = coeffs(polynom)[(n-k)+1]
      if(fnk<0)
        vv = (abs(BigFloat(fnk)))^(1/k)        
        (maxValue< vv) && (maxValue =vv)
      end      
    end
    return BigFloat(2* maxValue)
   end
  @inline function PLB(polynom::Polynomial) 
    revPoly = revPolynomial(polynom)
    return  floor(BigInt, 1/Kioustelidis_Float(revPoly))
   end
   @inline function PUB(polynom::Polynomial)
    return ceil(BigInt, Kioustelidis_Float(polynom))
  end
  @inline function cauchyII_Float(polynom:: Polynomial)
    maxValue = BigFloat(0)
    n = length(polynom)-1  
    fn = leading(polynom)  
    if(fn==0)
      throw(ErrorException("zero poly cauchyII"))
      return 1 
    end
    if(denominator(fn)==1)
      fn=numerator(fn)
    end
    #println("cauchy inside: typeof(n): $(typeof(n)) fn: $fn")
    for j = 0: n-1
      fj = coeffs(polynom)[j+1]
      if(denominator(fj)==1)
        fj=numerator(fj)
      end
      vv = (n * abs((fj)/fn))^(1/(n-j))
      (maxValue< vv) && (maxValue =vv)
    end
    #println(maxValue)
    return BigFloat(maxValue)
   end

   function cauchyI_Float(polynom:: Polynomial)
    maxValue = 0
    n = length(polynom)-1  
    fn = coeffs(polynom)[n+1]  
    for j = 0: (n-1)
      fj = coeffs(polynom)[j+1]
      vv = abs(fj/fn)
      (maxValue< vv) && (maxValue =vv)
      #end
    end
    return BigFloat(1+maxValue)
   end








    """ 
    Calculates upper bound (Cauchy) 
    """
    #= @inline function PUB(polynom::Polynomial)
        coefficients = coeffs(polynom)
        lead = leading(polynom)
        maxValue = 0
        sum = 0
        for i = 1:(lastindex(coefficients)-1)            
            rate = abs(coefficients[i]//lead)
            sum = sum + rate
            if(maxValue < rate)
                maxValue = rate
            end
        end
        if(sum< 1) 
          return 1
        end
        return maxValue + 1
    end =#

    function getBitSizeOfVector(cs) 
      maxSize = getCoefficientBitSize(cs[1])
      for i=2:lastindex(cs)
          bsi = getCoefficientBitSize(cs[i])
          bsi> maxSize && (maxSize=bsi)
      end
      return maxSize
  end
  
  function getBitSizeOfCoefficient(num)
      (num==0) && return 0
      r = Rational(num//1)
      return floor(Int,log2(abs(numerator(r)))+ log2(abs(denominator(r))))
  end

  function serializeVector(cfs)   
    return  join(map( item -> string(item) ,cfs),", ")
end

function gcdNumber(num1, num2)
  while(true)
    division = div(num1, num2)
    rem = num1 - num2 * division
    if (rem<=0) 
        return num2
    end 
    num1 = num2
    num2 = rem       
  end
end

function lcm(num1,num2)
  return div(num1,gcdNumber(num1,num2))*num2
end

function lcm(vec)
  if(length(vec)==0) 
    return 1
  end
    lcmi= vec[1]
    for i= 2:lastindex(vec)
      lcmi = lcm(lcmi,vec[i])
    end
    return lcmi
end

function toIntegerCoefficients(cfs)
  lcmi = lcm(map(r -> typeof(r)<:Rational ? denominator(r) : 1 , cfs ))
  return map(r-> BigInt(r*lcmi), cfs)
end

end # module 


#=
p= Polynomial([-1,-2,-3,-4])
println("len: $(length(p))")
println(PolynomialUtility.leading(p))
println(coeffs(p)[2+1])
println(p)
=#

