module AlgebraicNumber

using IterTools
  using StaticArrays
  using Polynomials
  export ContinuedFraction
  include("../PolynomialUtility/PolynomialUtility.jl")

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
        #println("== called")
        n = max(length(x.convergents),length(y.convergents))
        if(length(x.convergents)==n)
          for i=1:n-length(y.convergents)
            compute_next_convergent(y)
          end
        else
          for i=1:n-length(x.convergents)
            compute_next_convergent(x)
          end
        end
        #println(length(x.convergents), " ", length(y.convergents))
        if(x.convergents!=y.convergents || x.ready!=y.ready || x.op!=y.op || x.x!=y.x || x.y!=y.y || x.p!=y.p)
          return false
        end
        return true
        #=
        convergents::Array{T,1};
            #matrix::Union{Nothing,MArray{Tuple{2,4},T}};
            op:: Union{Nothing, Operation{T}}
            x::Union{Nothing,ContinuedFraction};
            y::Union{Nothing,ContinuedFraction};
            ready::Bool;
            ix::Int;  # The iteration states for x
            iy::Int;  # The iteration states for y
            p::Union{Nothing,Polynomial};
          =#
        #return isZero(x-y)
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
      if(a==b) 
        return ContinuedFraction(0)
      end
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
    i = i-1
    while i>0
      y,j = iterate(cf,i)
      i = i-1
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

  function compute_next_convergent(cf::ContinuedFraction) 
    if(cf.p == nothing) 
        _compute_next_convergent(cf)
    else
        _compute_next_convergent_polynom(cf)
    end
  end

  function _compute_next_convergent_polynom(cf::ContinuedFraction)  
    if(cf.ready == true)
      return false
    end
    T2 = getCFGenericParameter(cf)
    low = T2(floor(PolynomialUtility.PLB(cf.p)))
    up = T2(ceil(PolynomialUtility.PUB(cf.p)))

      while (true)
          mid = T2(ceil((low+up)/2))

          trans = PolynomialUtility.transformation(cf.p,mid)
          count = PolynomialUtility.signCount(trans)
          if(count==0)
              up = mid
          else
              low = mid
          end
          if(up-low <= 1)
              if(cf.p(low+1) == 0)
                  low = low+1
              end
              break
          end
      end
  if(cf.p(low) == 0)
      cf.ready = true
    end
    push!(cf.convergents, convert(T2,low));
    cf.p = PolynomialUtility.revPolynomial(PolynomialUtility.transformation(cf.p,low))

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
    printDetails && print(cf.op,"\n")
    end


    # Ready to compute next convergent, egest
    r =  floor(cf.op.a/cf.op.b)
    printDetails && print("\negest: ", r ,"\t")
    printDetails && print(cf.op)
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
   printDetails && print(cf.op)

    # If there are no more convergents to be computed
    if cf.op.b==cf.op.bx==cf.op.by==cf.op.bxy==0
      cf.ready = true
    end

    return true
  end

end # module


T = Int128

r1 = AlgebraicNumber.ContinuedFraction(T(5),T(17))
r2 = AlgebraicNumber.ContinuedFraction(T(7),T(13))
r12= r1 + r2
AlgebraicNumber.to_rational(r1)
AlgebraicNumber.to_rational(r2)
AlgebraicNumber.to_rational(r12)




