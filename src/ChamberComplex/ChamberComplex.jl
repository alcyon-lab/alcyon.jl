using LinearAlgebra
using AbstractAlgebra
using Combinatorics
using Polyhedra
import CDDLib

lib = CDDLib.Library()

function issubseth(rep::Rep, h::HRep, args...)
    f(el) = issubset(rep, el, args...)
    return all(f, hyperplanes(h)) && all(f, halfspaces(h))
end

"""
    issubsetv(v::VRep, p::Rep)
Returns whether `v` is a subset of `p` by checking whether each line, ray and
point of `v` belongs to `p`.
"""
function issubsetv(v::VRep, rep::Rep, args...)
    f(el) = in(el, rep, args...)
    return all(f, lines(v)) && all(f, rays(v)) && all(f, points(v))
end

# `issubsetv` would work just as well for this one
# We give a priority to `issubseth` as users are more likely to use
# hyperrectangles that have small H-representation than its polar the
# cross-polytope.
Base.issubset(p::VRepresentation, q::HRepresentation, args...) = issubseth(p, q, args...)
Base.issubset(p::HRepresentation, q::HRepresentation, args...) = issubseth(p, q, args...)
Base.issubset(p::VRepresentation, q::VRepresentation, args...) = issubsetv(p, q, args...)

"""
    issubset(p::Rep, q::Rep)
Returns whether `p` is a subset of `q`.
"""
function Base.issubset(p::Polyhedra.Polyhedron, q::Polyhedra.Polyhedron, args...)
    # We give a priority to `issubseth` for the same reason as above.
    if hrepiscomputed(q) || !(vrepiscomputed(p))
        return issubseth(p, q, args...)
    else
        return issubsetv(p, q, args...)
    end
end

function helper(L,first,last,Output,inter,Rk,A,ChamberComplex)
  if first==last+1
    return
  end
  if length(Output)+1 == last
    return
  end
  for i in first:last        

    if inter != 0
        K= Polyhedra.intersect(inter,L[i])
        KK= Polyhedra.intersect(K,Rk)
        if Polyhedra.dim(KK)==0
          continue
        end
        if CheckR(A,Polyhedra.rays(K))
          try
            push!(ChamberComplex[Polyhedra.dim(KK)],KK)
          catch
            ChamberComplex[Polyhedra.dim(KK)]=Any[KK]
          end
        end
        if Polyhedra.dim(KK)==0
          continue
        end
    else
      K=L[i]
      KK= Polyhedra.intersect(K,Rk)
      if Polyhedra.dim(KK)==0
        continue
      end
      if CheckR(A,Polyhedra.rays(K))
        try
          push!(ChamberComplex[Polyhedra.dim(KK)],KK)
        catch
          ChamberComplex[Polyhedra.dim(KK)]=Any[KK]
        end 
      end
    end
    
    helper(L,i+1,last,[Output;L[i]],K,Rk,A,ChamberComplex)

  end
end

  
function powerset_f(L,Rk,A,ChamberComplex)
    helper(L,1,length(L),[],0,Rk,A,ChamberComplex)
end

function find_Is(subset,m)
    Im = Matrix{Int64}(I, m, m)
    for s in subset
      Im[s,s]=0.0;
    end
  
    return [Ray(Im[:,y]) for y in 1:m]
end 


function CheckR(A,R)
  if length(R)==0
    return false
  end
  for r in R
    if Polyhedra.dim(polyhedron(hrep(A,r[:]),lib)) <= 0
      return false
    end
  end
  return true
end

function last(Cl)
  ll=length(Cl)

  for i in 1:ll
    if Cl[i] == 0
      continue
    end

    for j in 1:ll
      if i==j || Cl[j]==0
        continue
      end
      if Base.issubset(Cl[i],Cl[j])
        Cl[j] = 0
      end
    end
  end
  return filter(x -> x != 0 ,Cl)
end


function ChamberComplex(A)
  m,d=size(A)

  if rank(A)==d

    S = collect(powerset(1:m,d,d))
    Id = Matrix{Int64}(I, m, m); 
    
    Acolums =[Line(A[:,y]) for y in 1:d]
  
    Cones = []
    for s in S
      Is=find_Is(s,m)
      CAs=  polyhedron(vrep(Acolums,Is),lib )  
      push!(Cones,CAs)
    end
    
    #FİND RIGHT KERNEL 
    SS = MatrixSpace(AbstractAlgebra.ZZ, d, m)
    dd,rk = right_kernel(SS(transpose(A)))

    rk = transpose(rk)
    
    dd,rk=rref(rk)
    rk = Array(rk)    
    
    GRK = [Polyhedra.Line(rk[i,:]) for i in 1:dd]

    RightKernel =polyhedron(vrep(GRK),lib)
  
    CC =Dict()
    
    powerset_f(Cones,RightKernel,A,CC)
    
    ret = Any[]
    for item in CC
      ret= [ret;last(item.second)]
    end
    return ret
  else
    printf("matrix is not full rank")
  end 

  
end



