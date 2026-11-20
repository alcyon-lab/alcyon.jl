using Oscar
using LinearAlgebra
using AbstractAlgebra
using Combinatorics
using Polyhedra
import CDDLib

lib = CDDLib.Library()

"""
find ``$ I_s := \\{e_i \\in I : i \\in [m] \\setminus S\\} $``
"""
function find_Is(subset,m)
    Im = Matrix{Int64}(I, m, m)
    for s in subset
      Im[s,s]=0.0;
    end
  
    return [Ray(Im[:,y]) for y in 1:m]
end 

"""
find an appropriate integer polytope corresponding to each ``P_bi``
"""
function computeSummand(A,b)
    P= Polyhedra.polyhedron(hrep(A,b),lib)
    vs= collect(points(P))

    vv= reduce(hcat,vs[1])'
    
    bb = [b[i] - (A*vv)[i] for i in 1:length(b)]
    P= Polyhedra.polyhedron(hrep(A,bb),lib)
    vs= collect(points(P))
    nums=[]
    denoms= []
    
    for v in vs
       for i in v
            push!(nums,numerator(Rational(i)))
            push!(denoms,denominator(Rational(i)))
        end
    end

    gcdn=gcd(convert(Vector{Int}, nums))
    li= lcm(convert(Vector{Int}, denoms))/gcdn
    bbb = [li*i for i in bb]
    
    return Polyhedra.polyhedron(hrep(A,bbb),lib)
end


"""
Find and return rays of Chamber
"""
function Chamber(A,b)
    m,d=size(A)
  
    if rank(A)==d

      S = collect(powerset(1:m,d,d))

      Id = Matrix{Int64}(I, m, m); 
      
      Acolums =[Polyhedra.Line(A[:,y]) for y in 1:d]
    
          
      SS = MatrixSpace(AbstractAlgebra.ZZ, d, m)
      dd,rk = right_kernel(SS(transpose(A)))
  
      rk = transpose(rk)
      
      dd,rk=rref(rk)
      rk = Array(rk)    
      
      GRK = [Polyhedra.Line(rk[i,:]) for i in 1:dd]
      
      Chamber =createU(A)
  
      for s in S
          Is=find_Is(s,m)
          CAs=  Polyhedra.polyhedron(vrep(Acolums,Is),lib )
        
          if b in CAs
             Chamber= Polyhedra.intersect(Chamber,CAs)
          end
      end
      
   
      return Polyhedra.rays(Chamber)
  
    else
      printf("matrix is not full rank")
    end
    
end

"""
Find set of b's that won't make non-empy matrix A 

``U(A) = \\{ b \\in \\mathbf{R}^m$ : P_b \\neq \\emptyset \}}``

"""
function createU(A)
    m,d=size(A)
    zerosm = zeros((1, m))
    S = MatrixSpace(AbstractAlgebra.ZZ, d, m)
    dd,rk = right_kernel(S(transpose(A)))

    rk = transpose(rk)
    
    dd,rk=rref(rk)
    grk = Array(rk)

    GRK = [Polyhedra.Line(grk[i,:]) for i in 1:dd]
    
    rightkernel =Polyhedra.polyhedron(vrep(GRK),lib)   
    
    Im =Matrix{Int64}(I, m, m)
    rr = [Polyhedra.Ray(Im[row,:]) for row=1:m]
    orthant= Polyhedra.polyhedron(vrep(rr),lib)

    
    
    pos_ker = Polyhedra.intersect(orthant,rightkernel)

    pkr = [-r[:] for r=Polyhedra.rays(pos_ker)]
    
    pkr= reduce(hcat ,pkr)'
    mm,dd= size(pkr)
    
    P = Polyhedra.polyhedron(hrep(pkr,zeros(1,mm)[:]),lib)
    
    return P
end



function MinkowskiDecomposition(P::Oscar.polyhedron)
    ineq=P.FACETS
    m,d= size(ineq)
    b = convert(Vector{Int},ineq[:,1])
    A = convert(Matrix{Int}, ineq[begin:end, begin+1:end])
    B = Chamber(A,b)
    [computeSummand(A,bb[:]) for bb in B] 
    
end

