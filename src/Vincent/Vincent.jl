module VincentModule

using Polynomials
using StringBuilders

include("../PolynomialUtility/PolynomialUtility.jl")
include("../../benchmark/FileUtility.jl")

  """
  Calculates convergent by using previous two convergents
  """
  function recursiveFraction(f0::Rational,f1::Rational,a::Number)
    p=a* numerator(f1)   + numerator(f0)
    q=a* denominator(f1) + denominator(f0)
    return p//q
  end

  """ 
  Returns previous and last convergents (0 and inf)
  """
function getConvergents(cf::Vector)
  f0= cf[1] // 1
  if(length(cf)==1)
      return [1//0,f0]      
  end
  f1= (cf[2]* cf[1]+ 1) // cf[2]

  if(length(cf)==2)
        return [f0,f1]      
  end
  for i=3:lastindex(cf)
      fr=recursiveFraction(f0, f1, cf[i])
      f0=f1
      f1=fr
  end
  return [f0,f1] 
end
""" 
Returns the interval corresponfing to CF
"""
function getInterval(cf::Vector,sign::Int)
  f0,f1 =getConvergents(cf)
    if(sign==1)
      return [f0,f1]
    else
      return [-f1,-f0]
    end        
end

  """ 
CF (VAS) algorithm.
  """

  function VAS(polynom::Polynomial{<:Number}, cf::Vector{<:Number}, intervals::Vector{Vector{Number}}, sign::Int, sb)::Polynomial{<:Number} 

    # counter[1] = counter[1]+1
    # cfs = coeffs(polynom)
    # deg = length(cfs)-1
    # counter[2] = ((counter[2] * (counter[1]-1)) +deg)/counter[1]
    # deg > counter[3] && (counter[3]=deg)
    # bs = PolynomialUtility.getBitSizeOfVector(cfs)
    # counter[4] = ((counter[4] * (counter[1]-1)) +bs)/counter[1]
    # bs > counter[5] && (counter[5]=bs)
    # append!(sb, "$(counter[1]) deg:$(deg) bs: $(bs)\n")

    count_sign_changes= PolynomialUtility.signCount(coeffs(polynom))    
    if(count_sign_changes==0)
      #append!(sb, "no root\n")
        return polynom
    elseif(count_sign_changes==1) 
      addedInterval = getInterval(cf,sign)   
        push!(intervals,addedInterval)            
        #append!(sb, "addedInterval: $addedInterval\n")    
        return polynom
    end   
    isOneRoot = (polynom(1)==0)
    if(isOneRoot)
      cf_root_1= deepcopy(cf)    
      cf_root_1[end]=cf_root_1[end]+1
      root_corresponding_to_1=getConvergents(cf_root_1)[2]*sign 
      #append!(sb, "*********ROOT FOUND: [$root_corresponding_to_1,$root_corresponding_to_1]\n")  
      pq, rem = PolynomialUtility.syntheticDivision(polynom,  1)
      if(rem==0)      
        polynom = pq
      end
      push!(intervals,[root_corresponding_to_1,root_corresponding_to_1])
    end
    lowerbound= PolynomialUtility.PLB(polynom)    
    if lowerbound>1 
        modifiedlb = lowerbound-1
        polynom= PolynomialUtility.transformation(polynom,modifiedlb)          
        cf[end]=cf[end]+modifiedlb 
    end
    #append!(sb, "lowerbound: $lowerbound\n")  
    
    polynom01 = PolynomialUtility.revTransformation(polynom,1)
    cf01 = deepcopy(cf)
    push!(cf01,1)  
  
    polynom1inf = PolynomialUtility.transformation(polynom,1)
    cf1inf = deepcopy(cf)
    cf1inf[end]=cf1inf[end]+1

    #append!(sb, "callFor (01) cf: $cf \n") 
    VAS(polynom01,cf01,intervals,sign,sb)  

    #append!(sb, "callFor (1inf) cf: $cf \n") 
    VAS(polynom1inf,cf1inf,intervals,sign,sb)    
   return polynom     
  end

  """ 
Sorts isolation intervals
  """
  function sortIntervals(intervals::Vector{Vector{T}}) where T<:Number
    for i=1: lastindex(intervals)
      if(intervals[i][1]>intervals[i][2])
        temp= intervals[i][1]
        intervals[i][1]=intervals[i][2]
        intervals[i][2]=temp
      end
    end
    sort!(intervals, lt = (x,y) -> ((x[1] < y[1]) | ((x[1] == y[1]) & (x[2] < y[2]))))
  end

  """ 
Calculates (+ and -) root isolation intervals of polynomial using CF (VAS) method.
  """
 
#=
   function CF(A, M::Function, intervals)
    println("M: $(M(0)) - $(M(1))")
    if(A(0) == 0)
      push!(intervals, [M(0),M(0)])
      A = PolynomialUtility.divideX(A)
      CF(A, M , intervals)
    end
    V = PolynomialUtility.signCount(A)
    if (V==0)
      return
    end
    if(V==1)
      push!(intervals,[M(0), M(1//0)])
      return
    end
    b = PolynomialUtility.PLB(A)
    println("b: $b")
    if(b>1)
      A = PolynomialUtility.transformation(A,b)
      MM = (x) -> M(x+b)
      M = MM
    end
    CF( PolynomialUtility.transformation(A,1), (x) -> M(x+1), intervals )
    CF( PolynomialUtility.revTransformation(A,1), (x) -> M(1//(x+1)), intervals )
  end 
=#

  function Vincent(polynom::Polynomial{T}) where T<:Number    

    cf=[BigInt(0)]
    intervals=Vector{Vector{Number}}()

    sign =1
    sb =StringBuilder() 
    
    VAS(polynom,cf,intervals,sign,sb)
    #println("polynom before: $polynom")
     for interval in intervals 
      if(interval[1]==interval[2])
        pq, rem = PolynomialUtility.syntheticDivision(polynom,  interval[1])
        if(rem==0)     
          polynom = pq
        end
      end
    end     
    #println("polynom after reduction: $polynom")
    polynom_minus= PolynomialUtility.minusPolynomial(polynom)
    cf_minus=[BigInt(0)]
    sign= -1
    append!(sb, "Minus Polynomial\n")
    VAS(polynom_minus,cf_minus,intervals,sign, sb )
    
    FileUtility.writeToFile("VincentDetailed.txt",String(sb))

    sortIntervals(intervals)
    for i=1:lastindex(intervals)
      #println("one root in (", intervals[i][1], ", ", intervals[i][2], ")")
    end

    if(length(intervals)==0)
        #println("no real root")
    end
    
    return intervals
  end

  function _VincentDetailed(polynom::Polynomial{T}) where T<:Number 
    cf=[BigInt(0)]
    intervals=Vector{Vector{Number}}()

    sign =1
    sb =StringBuilder() 
    #counter =[0.0, 0, 0, 0, 0]
    VAS(polynom,cf,intervals,sign,sb )
    #println("polynom before: $polynom")
     for interval in intervals 
      if(interval[1]==interval[2])
        pq, rem = PolynomialUtility.syntheticDivision(polynom,  interval[1])
        if(rem==0)     
          polynom = pq
        end
      end
    end     
    #println("polynom after reduction: $polynom")
    polynom_minus= PolynomialUtility.minusPolynomial(polynom)
    cf_minus=[BigInt(0)]
    sign= -1
    append!(sb, "Minus Polynomial\n")
    VAS(polynom_minus,cf_minus,intervals,sign, sb )
    #summary = "count: $(counter[1]) deg mean: $(round(counter[2])) deg max: $(round(counter[3])) bs mean: $(round(counter[4])) bs max: $(round(counter[5]))"
    append!(sb,summary)
    #FileUtility.writeToFile("VincentDetailed.txt",String(sb))

    sortIntervals(intervals)
    for i=1:lastindex(intervals)
      #println("one root in (", intervals[i][1], ", ", intervals[i][2], ")")
    end

    if(length(intervals)==0)
        #println("no real root")
    end
    
    return intervals, String(sb), summary
  end


end # module



