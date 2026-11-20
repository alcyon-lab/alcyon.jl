using AbstractAlgebra
using Nemo

R, (x, y, z) = polynomial_ring(AbstractAlgebra.ZZ, [:x, :y, :z])
G, p = polynomial_ring(Nemo.ZZ, :p) #in honour of panagiotiani

function findprime(n)
    A=fill(2,n)
    count=1
    prime=2
    while count<n
        prime=prime+1
        divisor=1
        for i in 2:sqrt(prime)
            if prime%i == 0
                divisor=divisor+1
                break
            end
        end
        if divisor==1
            count=count+1
            A[count]=prime
        end
    end
    return A
end

function findpoints(t,n)
    A=findprime(n)
    U=[A[j]^i for i in 0:2*t-1, j in 1:n]
end

function findvalues(P,U)
    (m,n)=size(U)
    Values=[]
    for i in 1:m
        Values=push!(Values,evaluate(P,U[i,:]))
    end
    return Values
end

function buildL(l)
    t=length(l)
    L=G(0)
    for i in 1:t
        L=L+G(l[i])*p^(i-1)
    end
    return L
end

function factorprime(mis,A)
    t=length(mis)
    n=length(A)
    Exponents=fill([0],n)
    for i in 1:t
        number=mis[i]
        Temp=fill(0,n)
        for j in 1:n
            count=0
            while number%A[j]==0
                count=count+1
                number=number/A[j]
            end
            Temp[j]=count
        end
        Exponents[i]=Temp
    end
    return Exponents
end

function buildpol(Exp,ais)
    t=length(ais)
    polynomial=R(0)
    for i in 1:t-1
        polynomial=polynomial+Int(ais[i])*(x^Exp[i][1])*(y^Exp[i][2])*(z^Exp[i][3])
    end
    return polynomial
end

function benortiwari(Values)
    t=Int(length(Values)/2)
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(AbstractAlgebra.ZZ,t,t,V)
    t=rank(Vtemp)
    V=V[1:t,1:t]
    S=[Values[t+i] for i in 1:t]
    V=hcat(V,S)
    V=matrix(AbstractAlgebra.ZZ,t,t+1,V)
    l=nullspace(V)[2]
    l=l/l[t+1]
    L=buildL(l)
    mis=roots(L)
    Exp=factorprime(mis,[2,3,5])
    M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
    values=-Values[1:t]
    Helper=hcat(M,values)
    M=matrix(Nemo.ZZ,t,t+1,Helper)
    ais=nullspace(M)[2]
    pol=buildpol(Exp,ais)
    return pol
end

#U=findpoints(4,3)
#Values=findvalues(f,U)
#t=Int(length(Values)/2)
#V=[Values[i+j-1] for i in 1:t,j in 1:t]
#Vtemp=matrix(AbstractAlgebra.ZZ,t,t,V)
#t=rank(Vtemp)
#Vext=V[1:t,1:t+1]
#V=V[1:t,1:t]
#S=[Values[t+i] for i in 1:t]
#V=hcat(V,S)
#V=matrix(AbstractAlgebra.ZZ,t,t+1,V)
#l=nullspace(V)[2]
#l=l/l[t+1]
#L=buildL(l)
#mis=roots(L)
#Exp=factorprime(mis,[2,3,5])
#M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
#values=-Values[1:t]
#Helper=hcat(M,values)
#M=matrix(Nemo.ZZ,t,t+1,Helper)
#ais=nullspace(M)[2]
#pol=buildpol(Exp,ais)
#println(pol)

function main()
    f=105*(x^6)*z^2+101*(x^3)*y^4+103*x*(y^3)*z
    U=findpoints(4,3)
    Values=findvalues(f,U)
    bt=benortiwari(Values)
    println(bt)
end

#MATRICES IMPLEMENTATION

# map(a -> evaluate(a,[x,y,z],[1,1,1]),G)

function SymDet(Mat,vars,vals)
    #Make Abstract Algebra Matrix
    (n,m)=size(Mat)
    Mat=matrix(R,n,m,Mat)
    #Substitute values into Matrix and find Determinant
    return det(map(a -> evaluate(a, vars, vals), Mat))
end

function main2()
    M=[2*x^15 x^15;z z]
    U=findpoints(1,3)
    (m,n)=size(U)
    Values=[SymDet(M,[x,y,z],U[i,:]) for i in 1:m]
    Values=[constant_coefficient(d) for d in Values]
    bt=benortiwari(Values)
    println(bt)
end

main()
main2()
