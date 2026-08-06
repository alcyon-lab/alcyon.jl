using AbstractAlgebra
using Nemo
#Preprocess vol.2
function alexprocess(A,vars)
    n=length(vars)
    Helper=[A[i][j] for i in 1:length(A), j in 1:length(A[1])]
    extra=[0 for i in 1:n]
    for el in Helper
        if typeof(el)!= Int64
            Exp=[exp for exp in exponent_vectors(el)]
            for i in 1:length(Exp)
                for j in 1:n
                    if Exp[i][j]<extra[j]
                        extra[j]=Exp[i][j]
                    end
                end
            end
        end
    end
    return 1/prod([ vars[i]^extra[i] for i in 1:n])
end

function preprocess(A,vars)
    n = length(vars)
    extra = [0 for i in 1:n]
    for i in 1:length(A)
        for j in 1:length(A[1])
            if !isinteger(A[i][j])
                for k in 1:n
                    tmp=min([ M.degree(vars[k]) for M in A[i][j] ])
                    if tmp <extra[k]
                        extra[k]=tmp
                    end
                end
            end
        end
    end                       
    return 1/prod([ vars[i]^extra[i] for i in 1:n])
end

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

function benortiwari(blackbox, vars, t=1)

    nvars =length(vars)
    A=findprime(nvars)
    U=[A[j]^i for i in 0:2*t-1, j in 1:nvars]

    # constant_coefficient should be cast to BigInt
    Values=[ constant_coefficient(blackbox[1](blackbox[2],vars,U[i,:])) for i in 1:2*t]

    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(AbstractAlgebra.ZZ,t,t,V)
    t=rank(Vtemp)
    V=V[1:t,1:t]
    S=[Values[t+i] for i in 1:t]
    V=hcat(V,S)
    V=matrix(AbstractAlgebra.ZZ,t,t+1,V)
    l=nullspace(V)[2]
    l=l/l[t+1]

    G, p = polynomial_ring(Nemo.ZZ, :p) #in honour of panagiotiani
    
    L=sum([ l[i]*p^(i-1) for i in 1:t+1])

    mis=roots(L)
    Exp=factorprime(mis,[2,3,5])
    M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
    values=-Values[1:t]
    Helper=hcat(M,values)
    M=matrix(Nemo.ZZ,t,t+1,Helper)
    ais=nullspace(M)[2]
    
    return sum( [ Int(ais[i])* prod([ vars[j]^Exp[i][j] for j in 1:nvars ]) for i in 1:t])

end

#MATRICES IMPLEMENTATION

# map(a -> evaluate(a,[x,y,z],[1,1,1]),G)

function SymDet(Mat,vars,vals)
    #Make Abstract Algebra Matrix
    Mat=matrix(R,Mat)
    #Substitute values into Matrix and find Determinant
    return det(map(a -> evaluate(a, vars, vals), Mat))
end

function find_det(G,R)
    extra= preprocess(G,gens(R))
    println(extra)
    G = [[ e*extra for e in r] for r in G]
    bt=benortiwari([SymDet,G], gens(R))
    return bt/extra^length(G)
end

