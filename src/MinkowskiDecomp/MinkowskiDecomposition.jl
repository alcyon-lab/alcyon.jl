using Oscar

using LinearAlgebra
using AbstractAlgebra
using Combinatorics
using Bijections
using Polyhedra

import CDDLib

lib = CDDLib.Library()
"""
Find set of b's that won't make non-empy matrix A 

``U(A) = \\{ b \\in \\mathbf{R}^m : P_b \\neq \\emptyset \\}``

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



"""
Create a bijection for face and ``b_i``'s
"""
function facetDictionary(A,b,p)
    m,d = size(A)
    pdict = Dict()
    for i in 1:m
       pdict[A[i,:]] = p[i]
    end
    return Bijection(pdict)
end



"""
just create variables for computation of relation
"""
function setupRing(A,b)
    m,d= size(A)
    R,(x, b)= PolynomialRing(AbstractAlgebra.QQ, vcat(["x"*string(i) for i in 1:d],["b"*string(i) for i in 1:length(b)]); ordering=:lex)
    genR= gens(R)
    
    v = genR[begin:d]
    p = genR[d+1:end]
    
    return R,v,p
end



"""
There is a Cone for every face and this function find the generator rays of cones, then rays will be use as rows to define a face polytope
"""
function getFaces(A,b,p,FD)
    NF = normal_fan(Oscar.Polyhedron(A,b))

    faces= []

    for d in 1:Oscar.dim(NF)
        for cone in Oscar.cones(NF,d)
            face = []
        
            for ray in Oscar.rays(cone)
                rayy = -1*convert(Vector{Int}, ray)
                push!(face,FD[rayy])
            end
            
            push!(faces,face)
        end
    end

    return faces
end

"""
The generator rays in the getFaces() function are added to the A matrix and after the a Face polytopes are defined, ``U(A_F)`` will be calculate.
"""
function getRelationForFace(face,A,b,p,FD)
    m,d = size(A)
    
    RHS = [i for i in p]
    LHS = [A[row,:] for row in 1:m]
    
    for f in face
        push!(LHS,-1*FD(f))
        push!(RHS,-1*f)
        
    end
        
    mm = reduce(hcat,LHS)'
    UA = createU(mm)
    
    hs = halfspaces(UA)
    
    iea = [i.a for i in hs]
    LL = [ r for r in [sum(-i.*RHS) for i in iea] if r!= 0]
    return LL
end

"""
getRelationForFace() function will be call every face and uniqe relations will be returned
"""
function getAllRelation(A,b,p)
    FD = facetDictionary(A, b, p)
    faces=getFaces(A,b,p,FD)

    relations=[]

    for face in faces
        append!(relations,getRelationForFace(face,A,b,p,FD))
    end
        
    unique!(relations)
    return relations
end 

"""
``U(A_b)`` calculation
"""
function createCone(A,b)
    R,v,p = setupRing(A,b)
    relations=getAllRelation(A,b,p)
    
    E = [-[coeff(poly,t) for t in p] for poly in relations]
    Em = reduce(hcat,E)'
    m,d = size(Em)

    P = Polyhedra.polyhedron(hrep(Em,zeros((1,m))[:]),lib)

    PA = createU(A)
    NP = Polyhedra.intersect(P,PA)
    
    return Polyhedra.rays(P)
end

"""
Finding a integer polytope for a summand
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


function computeAllSummands(A,b)
    B = createCone(A,b)
    summands=[computeSummand(A,b[:]) for b in B]
    
    return summands
    
end

function MinkowskiDecomposition(P)
    ineq=P.FACETS
    m,d= size(ineq)
    b = convert(Vector{Int},ineq[:,1])
    A = convert(Matrix{Int}, ineq[begin:end, begin+1:end])
    @time begin
    computeAllSummands(A,b)
    end
end

function main(i)
    MinkowskiDecomposition(cube(i).pm_polytope)
end