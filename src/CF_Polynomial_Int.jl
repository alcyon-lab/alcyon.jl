module ContinuedFractions

  using IterTools
  using StaticArrays
  using Polynomials

  export ContinuedFraction, add


  function signCount(polynom::Polynomial)
      prevSign=sign(polynom[0])
      count=0
      for i=1:length(polynom)
          if(polynom[i]!=0)
              if(prevSign*sign(polynom[i])<0)
                  count=count+1
              end
              prevSign=sign(polynom[i])
          end
      end
      return count
  end
  """
      leading(polynom::Polynomial)
  returns leading coefficient of polynomial
  # Examples
  ```julia-repl
  julia> leading(Polynomial([7,-7,0,1]))
  1
  ```
  """
  function leading(polynom::Polynomial)
      return polynom[length(polynom)-1]
  end
  """
      syntheticDivision(polynom::Polynomial,a)
  returns quotient and remainder of division by (x+a)
  # Examples
  ```julia-repl
  julia> syntheticDivision(Polynomial([1,0,-2,3,-5]),1)
  (Polynomial(-6 + x + x^2), 1)
  ```
  """
  function syntheticDivision(polynom::Polynomial,a)
      degree=length(polynom)
      coefficientVector=Vector{BigInt}(undef, degree-1)
      coefficientVector[degree-1]=leading(polynom)
      for i=degree-2:-1:1
          coefficientVector[i]=coefficientVector[i+1]*a+polynom[i]
      end
      remainder=coefficientVector[1]*a+polynom[0]
      quotient=Polynomial(coefficientVector)
      return quotient,remainder
  end

  """
      transformation(polynom::Polynomial,a::Int)
  returns (x+a) trasformation of polynomial
  # Examples
  ```julia-repl
  julia> transformation(Polynomial([7, -7, 0, 1]),1)
  Polynomial(1 - 4*x + 3*x^2 + x^3)
  ```
  """
  function transformation(polynom::Polynomial,a::BigInt)
      degree=length(polynom)
      coefficientVector=Vector{BigInt}(undef, degree)
      quotient=polynom
      for i=degree:-1:2
          quotient,rem=syntheticDivision(quotient,a)
          coefficientVector[degree+1-i]=rem
      end
      coefficientVector[degree]=quotient[0]
      return Polynomial(coefficientVector)
  end
  """
      revPolynomial(polynom::Polynomial)
  returns (1/x) trasformation of polynomial
  # Examples
  ```julia-repl
  julia> revPolynomial(Polynomial([7, -7, 0, 1]))
  Polynomial(1 - 7*x^2 + 7*x^3)
  ```
  """
  function revPolynomial(polynom::Polynomial)
      return Polynomial(reverse(coeffs(polynom)))
  end
  """
      revTransformation(polynom::Polynomial,a)
  returns (1/(x+a)) trasformation of polynomial
  # Examples
  ```julia-repl
  julia> revTransformation(Polynomial([7,-7, 0,1]),1)
  Polynomial(1 + 7*x + 14*x^2 + 7*x^3)
  ```
  """
  function revTransformation(polynom::Polynomial,a)
      return transformation(revPolynomial(polynom),a)
  end
  """
      minusPolynomial(polynom::Polynomial)
  returns p(-x) polynomial
  # Examples
  ```julia-repl
  julia> minusPolynomial(Polynomial([7,-7, 0,1]))
  Polynomial(7 + 7*x - x^3)
  ```
  """
  function minusPolynomial(polynom::Polynomial)
      coefficients=coeffs(polynom)
      T=typeof(coefficients[1])
      minusPolynomCoeffs=Vector{T}(undef, length(coefficients))
      for i=1:length(coefficients)
          minusPolynomCoeffs[i]=(-1)^(i+1)*coefficients[i]
      end
      return Polynomial(minusPolynomCoeffs)
  end
  """
      getFraction(contFraction::Vector)
  evaluates and returns continued fraction at points 0 and infinity
  # Examples
  ```julia-repl
  julia> getFractionLimits([1,2,1])
  (3//2, 4//3)
  ```
  """
  function getFractionLimits(contFraction::Vector)
      f0= contFraction[1] // 1
      if(length(contFraction)==1)
          f1=Inf
          return f0,f1
      else
          f1= (contFraction[2]* contFraction[1]+ 1) // contFraction[2]
          if(length(contFraction)==2)
              return f0,f1
          else
              for i=3:length(contFraction)
                  p=contFraction[i]* numerator(f1)   + numerator(f0)
                  q=contFraction[i]* denominator(f1) + denominator(f0)
                  f0=f1
                  f1=p//q
              end
              return f0, f1
          end
      end
  end
  """
      divideX(polynom::Polynomial)
  divides polynomial by X assuming constant coefficient is zero
  # Examples
  ```julia-repl
  julia> divideX(Polynomial([0,1,2]))
  Polynomial(1 + 2*x)
  ```
  """
  function divideX(polynom::Polynomial)
      coefficientVector=deepcopy(coeffs(polynom))
      popfirst!(coefficientVector)
      return Polynomial(coefficientVector)
  end

  """
      PLB(polynom::Polynomial)
  calculates positive lower bound of polynomial
  # Examples
  ```julia-repl
  julia> PLB(Polynomial([1,0,-2,6,3]))
  1//7
  ```
  """
  function PLB(polynom::Polynomial)
      revPoly= revPolynomial(polynom)
      return 1 // PUB(revPoly)
  end
  """
      PUB(polynom::Polynomial)
  calculates positive lower upper of polynomial (Cauchy bound)
  # Examples
  ```julia-repl
  julia> PUB(Polynomial([1,0,-2,6,3]))
  3//1
  ```
  """
  function PUB(polynom::Polynomial)
      coefficients=coeffs(polynom)
      lead=leading(polynom)
      maxValue=0
      for i=1:length(coefficients)
          rate=abs(coefficients[i]//lead)
          if(maxValue<rate)
              maxValue=rate
          end
      end
      return maxValue+1
  end




  mutable struct ContinuedFraction{T}
            convergents::Array{BigInt,1};
            matrix::Union{Nothing,MArray{Tuple{2,4},T}};
            x::Union{Nothing,ContinuedFraction};
            y::Union{Nothing,ContinuedFraction};
            ready::Bool;
            ix::Int;  # The iteration states for x
            iy::Int;  # The iteration states for y
            p::Union{Nothing,Polynomial};

        end


    function ContinuedFraction(el::Polynomial{T})  where {T<:Number}
        return ContinuedFraction{Polynomial{T}}(Array{T,1}(), nothing, nothing, nothing, false, 1, 1, el)
    end

    function ContinuedFraction(el::T)  where {T<:Number}
      return ContinuedFraction{T}([T(el)], MArray{Tuple{2,4},T}([T(0) T(0) T(0) T(0); T(0) T(0) T(0) T(0)]),nothing ,nothing,true,1,1,nothing)
    end

    function ContinuedFraction(numerator::T,denominator::T) where {T<:Number}
      return ContinuedFraction{T}([], MArray{Tuple{2,4},T}([T(numerator) T(0) T(0) T(0); T(denominator) T(0) T(0) T(0)]),nothing ,nothing,false,1,1,nothing)
    end

    function ContinuedFraction(a::Array{T,1})  where {T<:Number}
      return ContinuedFraction{T}(a, MArray{Tuple{2,4},T}([T(0) T(0) T(0) T(0); T(0) T(0) T(0) T(0)]),nothing ,nothing,true,1,1,nothing)
    end

    function add(a::ContinuedFraction{T}, b::ContinuedFraction{T}) where {T}
        return ContinuedFraction{T}([],SA[T(0) T(1) T(1) T(0); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
    end
    #-------------
      function add(a::ContinuedFraction{Polynomial}, b::ContinuedFraction{Polynomial{T}}) where {T<:Number}
          return  ContinuedFraction{T}([],SA[T(0) T(1) T(1) T(0); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
      end

      function add(a::ContinuedFraction{T}, b::ContinuedFraction{Polynomial{T}}) where {T<:Number}
          return  ContinuedFraction{T}([],SA[T(0) T(1) T(1) T(0); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
      end

      function add(a::ContinuedFraction{Polynomial{T}}, b::ContinuedFraction{T}) where {T<:Number}
          return  ContinuedFraction{T}([],SA[T(0) T(1) T(1) T(0); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
      end
      #-=============


      function subtract(a::ContinuedFraction{T}, b::ContinuedFraction{T}) where {T}
          return ContinuedFraction{T}([],SA[T(0) T(1) T(-1) T(0); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
      end

      #-------------
        function subtract(a::ContinuedFraction{Polynomial{T}}, b::ContinuedFraction{Polynomial{T}}) where {T<:Number}
            return  ContinuedFraction{T}([],SA[T(0) T(1) T(-1) T(0); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
        end

        function subtract(a::ContinuedFraction{T}, b::ContinuedFraction{Polynomial{T}}) where {T<:Number}
            return  ContinuedFraction{T}([],SA[T(0) T(1) T(-1) T(0); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
        end

        function subtract(a::ContinuedFraction{Polynomial{T}}, b::ContinuedFraction{T}) where {T<:Number}
            return  ContinuedFraction{T}([],SA[T(0) T(1) T(-1) T(0); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
        end
        #-=============


      function multiply(a::ContinuedFraction{T}, b::ContinuedFraction{T}) where {T}
          return ContinuedFraction{T}([],SA[T(0) T(0) T(0) T(1); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
      end
      #-------------
        function multiply(a::ContinuedFraction{Polynomial{T}}, b::ContinuedFraction{Polynomial{T}}) where {T<:Number}
            return  ContinuedFraction{T}([],SA[T(0) T(0) T(0) T(1); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
        end

        function multiply(a::ContinuedFraction{T}, b::ContinuedFraction{Polynomial{T}}) where {T<:Number}
            return  ContinuedFraction{T}([],SA[T(0) T(0) T(0) T(1); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
        end

        function multiply(a::ContinuedFraction{Polynomial{T}}, b::ContinuedFraction{T}) where {T<:Number}
            return  ContinuedFraction{T}([],SA[T(0) T(0) T(0) T(1); T(1) T(0) T(0) T(0)], a, b, false,1,1,nothing)
        end
        #-=============

      function divide(a::ContinuedFraction{T}, b::ContinuedFraction{T}) where {T}
          return ContinuedFraction{T}([],SA[T(0) T(1) T(0) T(0); T(0) T(0) T(1) T(0)], a, b, false,1,1,nothing)
      end

      #-------------
        function divide(a::ContinuedFraction{Polynomial{T}}, b::ContinuedFraction{Polynomial{T}}) where {T<:Number}
            return ContinuedFraction{T}([],SA[T(0) T(1) T(0) T(0); T(0) T(0) T(1) T(0)], a, b, false,1,1,nothing)
        end

        function divide(a::ContinuedFraction{T}, b::ContinuedFraction{Polynomial{T}}) where {T<:Number}
            return ContinuedFraction{T}([],SA[T(0) T(1) T(0) T(0); T(0) T(0) T(1) T(0)], a, b, false,1,1,nothing)
        end

        function divide(a::ContinuedFraction{Polynomial{T}}, b::ContinuedFraction{T}) where {T<:Number}
            return ContinuedFraction{T}([],SA[T(0) T(1) T(0) T(0); T(0) T(0) T(1) T(0)], a, b, false,1,1,nothing)
        end
        #-=============

      iteration_limit_to_rational=1000

  function to_rational(cf::ContinuedFraction{T}) where {T}
      count=0
    while (!cf.ready && count<iteration_limit_to_rational)
      compute_next_convergent(cf)
      count=count+1
    end

    i = size(cf.convergents)[1]
    x = Rational(cf.convergents[i])
    i= i-1
    while i>0
      y,j = iterate(cf,i)
      i=i-1
      x = Rational(y) + 1/x
    end
    print(cf.convergents," = ", x,"\n")
    return x
  end

  function to_rational(cf::ContinuedFraction{Polynomial{T}}) where {T}
      count=0
    while (!cf.ready && count<iteration_limit_to_rational)
      compute_next_convergent(cf)
      #println("count: ",count)
      count=count+1
    end

    i = size(cf.convergents)[1]
    x = Rational(cf.convergents[i])
    i= i-1
    while i>0
      y,j = iterate(cf,i)
      i=i-1
      x = Rational(y) + 1/x
    end
    print(cf.convergents," = ", x,"\n")
    return x
  end

  function compute(cf::ContinuedFraction{T}) where {T}
    while !cf.ready
      compute_next_convergent(cf)
    end
  end

  IteratorSize(::Type{<:ContinuedFraction}) = SizeUnknown()

  # We could also allow infinite iteration by returning Inf after some point
  # But this would make impossible to reverse iterate for to_rational
  function iterate(cf::ContinuedFraction{T}, state::Int64) where {T}
   while state > size(cf.convergents)[1]
      if !compute_next_convergent(cf)
        return nothing
      end
   end
   return (cf.convergents[state], state+1)
  end

  function compute_next_convergent(cf::ContinuedFraction{Polynomial{T}})  where {T}
    if(cf.ready==true)
      return false
    end

    low=BigInt(floor(PLB(cf.p)))
      up=BigInt(ceil(PUB(cf.p)))

      upfirst=up
      while (true)
          mid=BigInt(ceil((low+up)/2))

          trans=transformation(cf.p,mid)
          count=signCount(trans)
          if(count==0)
              up=mid
          else
              low=mid
          end
          if(up-low<=1)
              if(cf.p(low+1)==0)
                  low=low+1
              end
              break
          end
      end

      #return low, revPolynomial(transformation(cf.p,low))



    if(cf.p(low)==0)
      cf.ready=true
    end
    #println(low," ",typeof(low))

    push!(cf.convergents, convert(BigInt,low));
    #println(cf.p, " gcd: ", GCD(coeffs(cf.p)))
    cf.p=revPolynomial(transformation(cf.p,low))


    return true
  end


  function compute_next_convergent(cf::ContinuedFraction{T})  where {T}
    # If there are no more convergents to compute, return false
    if cf.ready
      return false
    end



    # While not ready to compute the next convergent, ingest
    while true

      # If there are no more convergents to be computed
      if cf.matrix[2,1]==cf.matrix[2,2]==cf.matrix[2,3]==cf.matrix[2,4]==0
        break
      end

      # Check if we have operands to ingest from. If not, egest
      if (cf.x == nothing) & (cf.y == nothing)
        break;
      end

      r1 =( cf.matrix[2,1]==0 ? ( cf.matrix[1,1]==0 ? NaN : Inf ) : floor(cf.matrix[1,1]/cf.matrix[2,1]) );
      r2 =( cf.matrix[2,2]==0 ? ( cf.matrix[1,1]==0 ? NaN : Inf ) : floor(cf.matrix[1,2]/cf.matrix[2,2]) );
      r3 =( cf.matrix[2,3]==0 ? ( cf.matrix[1,1]==0 ? NaN : Inf ) : floor(cf.matrix[1,3]/cf.matrix[2,3]) );
      r4 =( cf.matrix[2,4]==0 ? ( cf.matrix[1,1]==0 ? NaN : Inf ) : floor(cf.matrix[1,4]/cf.matrix[2,4]) );

      # Ready to egest
      if ( (r1 == r2)   & (r1 == r3)  & (r1 == r4) )
        break;
      end



      # Choose x or y
      if  ( !((cf.matrix[2,1]==0)|(cf.matrix[2,2]==0)|(cf.matrix[2,3]==0)) ? abs(r2-r1) > abs(r3-r1) :  ((cf.matrix[2,1] == 0) & (cf.matrix[2,2] != 0) & (cf.matrix[2,3] == 0)) | ((cf.matrix[2,1] != 0) & (cf.matrix[2,2] == 0) & (cf.matrix[2,3] != 0)) )
          if (cf.x.ready & ( cf.ix > size(cf.x.convergents)[1])) | (cf.x==nothing)
            cf.matrix[1,1] = cf.matrix[1,2]
            cf.matrix[2,1] = cf.matrix[2,2]
            cf.matrix[1,3] = cf.matrix[1,4]
            cf.matrix[2,3] = cf.matrix[2,4]
          else
            p, cf.ix = iterate(cf.x,cf.ix)
            #print("p=", p, "ix=", cf.ix , "\n")

            tmp = cf.matrix[1,1]
            #print("tmp: ",tmp,"\n")

            cf.matrix[1,1] = cf.matrix[1,2]
            #print("tmp: ",tmp,"\n\n\n")

            cf.matrix[1,2] = tmp + cf.matrix[1,2] * p
            tmp = cf.matrix[1,3]
            cf.matrix[1,3] = cf.matrix[1,4]
            cf.matrix[1,4] = tmp + cf.matrix[1,3] * p
            tmp = cf.matrix[2,1]
            cf.matrix[2,1] = cf.matrix[2,2]
            cf.matrix[2,2] = tmp + cf.matrix[2,2] * p
            tmp = cf.matrix[2,3]
            cf.matrix[2,3] = cf.matrix[2,4]
            cf.matrix[2,4] = tmp + cf.matrix[2,3] * p
          end
      else
          if (cf.y.ready & ( cf.iy > size(cf.y.convergents)[1])) | (cf.y==nothing)
            cf.matrix[1,1] = cf.matrix[1,3]
            cf.matrix[2,1] = cf.matrix[2,3]
            cf.matrix[1,2] = cf.matrix[1,4]
            cf.matrix[2,2] = cf.matrix[2,4]
          else
            p, cf.iy = iterate(cf.y,cf.iy)
            #print("p=", p, "iy=",cf.iy , "\n")
            tmp = cf.matrix[1,1]
            #print("tmp: ",tmp,"\n")
            cf.matrix[1,1] = cf.matrix[1,3]
            #print("tmp: ",tmp,"\n\n\n")

            cf.matrix[1,3] = tmp + cf.matrix[1,3] * p
            tmp = cf.matrix[1,2]
            cf.matrix[1,2] = cf.matrix[1,4]
            cf.matrix[1,4] = tmp + cf.matrix[1,4] * p
            tmp = cf.matrix[2,1]
            cf.matrix[2,1] = cf.matrix[2,3]
            cf.matrix[2,3] = tmp + cf.matrix[2,3] * p
            tmp = cf.matrix[2,2]
            cf.matrix[2,2] = cf.matrix[2,4]
            cf.matrix[2,4] = tmp + cf.matrix[2,4] * p
            #cf.matrix = cf.matrix * SMatrix{4,4}(0, 0, 1, 0,   0, 0, 0, 1,   1, 0, p, 0,   0, 1, 0, p)
          end
      end
      #print(cf.matrix,"\n")
    end

    # Ready to compute next convergent, egest
    r =  floor(cf.matrix[1,1]/cf.matrix[2,1])
    tmp1 = cf.matrix[2,1]
    tmp2 = cf.matrix[2,2]
    tmp3 = cf.matrix[2,3]
    tmp4 = cf.matrix[2,4]
    cf.matrix[2,1] = cf.matrix[1,1] - r * cf.matrix[2,1]
    cf.matrix[2,2] = cf.matrix[1,2] - r * cf.matrix[2,2]
    cf.matrix[2,3] = cf.matrix[1,3] - r * cf.matrix[2,3]
    cf.matrix[2,4] = cf.matrix[1,4] - r * cf.matrix[2,4]
    cf.matrix[1,1] = tmp1
    cf.matrix[1,2] = tmp2
    cf.matrix[1,3] = tmp3
    cf.matrix[1,4] = tmp4
   push!(cf.convergents,r);

    # If there are no more convergents to be computed
    if cf.matrix[2,1]==cf.matrix[2,2]==cf.matrix[2,3]==cf.matrix[2,4]==0
      cf.ready = true
    end

    return true
  end

  function GCD(num1::Number, num2:: Number)
      large=abs(num2)
      small=abs(num1)
      if(abs(num1)>abs(num2))
          large= abs(num1)
          small=abs(num2)
          if(small==0)
              return large
          elseif(small==1)
              return 1
          end
    end
        if(large==small)
            return small
        end
        println("ls:: ",large," ",small)
      while(true)
          q= BigInt(floor(large/small))
          rem= large-small*q
          println("q:rem: ",q," ",rem," ",large," ",small)
          if rem==0
              return small
          else
              large=small
              small=rem
          end
      end
  end

  function GCD(vec:: Vector{BigInt})
      gcd=GCD(vec[1],vec[2])
      for i=3:length(vec)
          #println(gcd," ",vec[i])
          gcd=GCD(gcd, vec[i])
          if(gcd==1)
              return 1
          end
      end
      return gcd
  end

end # Module ContinuedFractions
