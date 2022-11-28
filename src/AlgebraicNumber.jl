module AlgebraicNumber

using IterTools
  using StaticArrays
  using Polynomials

  export ContinuedFraction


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

  function leading(polynom::Polynomial)
      return polynom[length(polynom)-1]
  end

  function syntheticDivision(polynom::Polynomial,a)
      degree=length(polynom)
      T2= typeof(a)
      coefficientVector=Vector{T2}(undef, degree-1)
      coefficientVector[degree-1]=leading(polynom)
      for i=degree-2:-1:1
          coefficientVector[i]=coefficientVector[i+1]*a+polynom[i]
      end
      remainder=coefficientVector[1]*a+polynom[0]
      quotient=Polynomial(coefficientVector)
      return quotient,remainder
  end


  function transformation(polynom::Polynomial,a)
      degree=length(polynom)
      T2= typeof(a)
      coefficientVector=Vector{T2}(undef, degree)
      quotient=polynom
      for i=degree:-1:2
          quotient,rem=syntheticDivision(quotient,a)
          coefficientVector[degree+1-i]=rem
      end
      coefficientVector[degree]=quotient[0]
      return Polynomial(coefficientVector)
  end

  function revPolynomial(polynom::Polynomial)
      return Polynomial(reverse(coeffs(polynom)))
  end

  function revTransformation(polynom::Polynomial,a)
      return transformation(revPolynomial(polynom),a)
  end

  function minusPolynomial(polynom::Polynomial)
      coefficients=coeffs(polynom)
      T=typeof(coefficients[1])
      minusPolynomCoeffs=Vector{T}(undef, length(coefficients))
      for i=1:length(coefficients)
          minusPolynomCoeffs[i]=(-1)^(i+1)*coefficients[i]
      end
      return Polynomial(minusPolynomCoeffs)
  end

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

  function divideX(polynom::Polynomial)
      coefficientVector=deepcopy(coeffs(polynom))
      popfirst!(coefficientVector)
      return Polynomial(coefficientVector)
  end


  function PLB(polynom::Polynomial)
      revPoly= revPolynomial(polynom)
      return 1 // PUB(revPoly)
  end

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


  mutable struct Operation{T}
    a:: T 
    ax:: T 
    ay:: T
    axy:: T 
    b:: T 
    bx:: T 
    by:: T 
    bxy:: T     
  end

  function Operation(array::MArray{Tuple{2,4},T})  where {T<:Number}
    return Operation{T}(array[1,1], array[1,2],array[1,3],array[1,4],array[2,1],array[2,2],array[2,3],array[2,4])
  end

  mutable struct ContinuedFraction{T}
            convergents::Array{T,1};
            #matrix::Union{Nothing,MArray{Tuple{2,4},T}};
            op:: Union{Nothing, Operation{T}}
            x::Union{Nothing,ContinuedFraction};
            y::Union{Nothing,ContinuedFraction};
            ready::Bool;
            ix::Int;  # The iteration states for x
            iy::Int;  # The iteration states for y
            p::Union{Nothing,Polynomial};

        end

    function Base.:+(x::ContinuedFraction, y::ContinuedFraction)
        return add(x,y)
    end
    function Base.:-(x::ContinuedFraction, y::ContinuedFraction)
        return subtract(x,y)
    end
    function Base.:*(x::ContinuedFraction, y::ContinuedFraction)
        return multiply(x,y)
    end
    function Base.:/(x::ContinuedFraction, y::ContinuedFraction)
        return divide(x,y)
    end

    function Base.:(==)(x::ContinuedFraction, y::ContinuedFraction)
        println("== called")
        return isZero(x-y)
    end

    function isZero(cf::ContinuedFraction{T}) where {T}
        println("iszero:  ", cf.convergents," ",cf.matrix)
        if(length(cf.convergents)>=1)
            if(cf.convergents[1]==0)
                return true
            end
        elseif(length(cf.convergents)>=1)
            if(cf.op.a==0)
                return true
            end
        end
        return false
    end
  

    function ContinuedFraction(polynom::Polynomial{T})  where {T<:Number}
        return ContinuedFraction{T}(Array{T,1}(), nothing, nothing, nothing, false, 1, 1, polynom)
    end

    function ContinuedFraction(el::T)  where {T<:Number}
      return ContinuedFraction{T}([T(el)], Operation(MArray{Tuple{2,4}, T}([T(0) T(0) T(0) T(0); T(0) T(0) T(0) T(0)])) ,nothing ,nothing,true,1,1,nothing)
    end

    function ContinuedFraction(numerator::T,denominator::T) where {T<:Number}
      return ContinuedFraction{T}([], Operation(MArray{Tuple{2,4}, T}([T(numerator) T(0) T(0) T(0); T(denominator) T(0) T(0) T(0)])),nothing ,nothing,false,1,1,nothing)
    end

    function ContinuedFraction(a::Array{T,1})  where {T<:Number}
      return ContinuedFraction{T}(a, Operation(MArray{Tuple{2,4}, T}([T(0) T(0) T(0) T(0); T(0) T(0) T(0) T(0)]))nothing ,nothing,true,1,1,nothing)
    end

    function getCFGenericParameter(a::ContinuedFraction{T1}) where T1
        if(a.p == nothing) 
            return T1
        else
            return typeof(a.p[1])
        end        
    end

    function add(a::ContinuedFraction, b::ContinuedFraction)
        T = getCFGenericParameter(a)
        return ContinuedFraction{T}([],Operation(MArray{Tuple{2,4}, T}([T(0) T(1) T(1) T(0); T(1) T(0) T(0) T(0)])), a, b, false,1,1,nothing)
    end
    
    function subtract(a::ContinuedFraction, b::ContinuedFraction)
        T = getCFGenericParameter(a)
        return ContinuedFraction{T}([],Operation(MArray{Tuple{2,4}, T}([T(0) T(1) T(-1) T(0); T(1) T(0) T(0) T(0)])), a, b, false,1,1,nothing)
    end

    function multiply(a::ContinuedFraction, b::ContinuedFraction) 
        T = getCFGenericParameter(a)
        return ContinuedFraction{T}([],Operation(MArray{Tuple{2,4}, T}([T(0) T(0) T(0) T(1); T(1) T(0) T(0) T(0)])), a, b, false,1,1,nothing)
    end

    function divide(a::ContinuedFraction, b::ContinuedFraction)
        T = getCFGenericParameter(a)
        return ContinuedFraction{T}([],Operation(MArray{Tuple{2,4}, T}([T(0) T(1) T(0) T(0); T(0) T(0) T(1) T(0)])), a, b, false,1,1,nothing)
    end

        
      iteration_limit_to_rational=100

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
    #print("xx",cf.convergents," = ", x,"\n")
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

  function compute_next_convergent(cf::ContinuedFraction) 
    if(cf.p == nothing) 
        _compute_next_convergent(cf)
    else
        _compute_next_convergent_polynom(cf)
    end
  end

  function _compute_next_convergent_polynom(cf::ContinuedFraction)  
    if(cf.ready==true)
      return false
    end
    T2 =getCFGenericParameter(cf)
    low=T2(floor(PLB(cf.p)))
      up=T2(ceil(PUB(cf.p)))

      upfirst=up
      while (true)
          mid=T2(ceil((low+up)/2))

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

    push!(cf.convergents, convert(T2,low));
    #println(cf.p, " gcd: ", GCD(coeffs(cf.p)))
    cf.p=revPolynomial(transformation(cf.p,low))


    return true
  end


  function _compute_next_convergent(cf::ContinuedFraction{T})  where {T}
    # If there are no more convergents to compute, return false
    if cf.ready
      return false
    end

    printDetails = false

    # While not ready to compute the next convergent, ingest
    while true

      # If there are no more convergents to be computed

      if cf.op.b==cf.op.bx==cf.op.by==cf.op.bxy==0
        break
      end

      # Check if we have operands to ingest from. If not, egest
      if (cf.x == nothing) & (cf.y == nothing)
        break;
      end

      r1 =( cf.op.b==0 ? ( cf.op.a==0 ? NaN : Inf ) : floor(cf.op.a/cf.op.b) );
      r2 =( cf.op.bx==0 ? ( cf.op.a==0 ? NaN : Inf ) : floor(cf.op.ax/cf.op.bx) );
      r3 =( cf.op.by==0 ? ( cf.op.a==0 ? NaN : Inf ) : floor(cf.op.ay/cf.op.by) );
      r4 =( cf.op.bxy==0 ? ( cf.op.a==0 ? NaN : Inf ) : floor(cf.op.axy/cf.op.bxy) );

      # Ready to egest
      if ( (r1 == r2)   & (r1 == r3)  & (r1 == r4) )
        break;
      end



      # Choose x or y
      if  ( !((cf.op.b==0)|(cf.op.bx==0)|(cf.op.by==0)) ? abs(r2-r1) > abs(r3-r1) :  ((cf.op.b == 0) & (cf.op.bx != 0) & (cf.op.by == 0)) | ((cf.op.b != 0) & (cf.op.bx == 0) & (cf.op.by != 0)) )
          if (cf.x.ready & ( cf.ix > size(cf.x.convergents)[1])) | (cf.x==nothing)
            cf.op.a = cf.op.ax
            cf.op.b = cf.op.bx
            cf.op.ay = cf.op.axy
            cf.op.by = cf.op.bxy
          else
            p, cf.ix = iterate(cf.x,cf.ix)
            

            printDetails && print("\ningest x: ", cf.x.convergents , "\t" )

            tmp = cf.op.a
          

            cf.op.a = cf.op.ax
     

            cf.op.ax = tmp + cf.op.ax * p
            tmp = cf.op.ay
            cf.op.ay = cf.op.axy
            cf.op.axy = tmp + cf.op.ay * p
            tmp = cf.op.b
            cf.op.b = cf.op.bx
            cf.op.bx = tmp + cf.op.bx * p
            tmp = cf.op.by
            cf.op.by = cf.op.bxy
            cf.op.bxy = tmp + cf.op.by * p
          end
      else
          if (cf.y.ready & ( cf.iy > size(cf.y.convergents)[1])) | (cf.y==nothing)
            cf.op.a = cf.op.ay
            cf.op.b = cf.op.by
            cf.op.ax = cf.op.axy
            cf.op.bx = cf.op.bxy
          else
            p, cf.iy = iterate(cf.y,cf.iy)

            printDetails && print("\ningest y: ", cf.y.convergents, "\t" )

   
            tmp = cf.op.a

            cf.op.a = cf.op.ay
 

            cf.op.ay = tmp + cf.op.ay * p
            tmp = cf.op.ax
            cf.op.ax = cf.op.axy
            cf.op.axy = tmp + cf.op.axy * p
            tmp = cf.op.b
            cf.op.b = cf.op.by
            cf.op.by = tmp + cf.op.by * p
            tmp = cf.op.bx
            cf.op.bx = cf.op.bxy
            cf.op.bxy = tmp + cf.op.bxy * p
            
          end
      end
    printDetails && print(cf.matrix,"\n")
    end
    printDetails && print("\negest: ")
    printDetails && print(cf.matrix)

    # Ready to compute next convergent, egest
    r =  floor(cf.op.a/cf.op.b)
    tmp1 = cf.op.b
    tmp2 = cf.op.bx
    tmp3 = cf.op.by
    tmp4 = cf.op.bxy
    cf.op.b = cf.op.a - r * cf.op.b
    cf.op.bx = cf.op.ax - r * cf.op.bx
    cf.op.by = cf.op.ay - r * cf.op.by
    cf.op.bxy = cf.op.axy - r * cf.op.bxy
    cf.op.a = tmp1
    cf.op.ax = tmp2
    cf.op.ay = tmp3
    cf.op.axy = tmp4
   push!(cf.convergents,r);
   printDetails && print("\t")
   printDetails && print(cf.matrix)

    # If there are no more convergents to be computed
    if cf.op.b==cf.op.bx==cf.op.by==cf.op.bxy==0
      cf.ready = true
    end

    return true
  end

end # module
