#BEN-OR TIWARI FOR DETERMINANT OF POLYNOMIAL MATRICES

using AbstractAlgebra
using Nemo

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
    Values=[ blackbox[1](blackbox[2],vars,U[i,:]) for i in 1:2*t]

    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(AbstractAlgebra.ZZ,t,t,V)
    t=rank(Vtemp)
    V=V[1:t,1:t]
    S=[Values[t+i] for i in 1:t]
    V=hcat(V,S)
    V=matrix(AbstractAlgebra.ZZ,t,t+1,V)
    l=nullspace(V)[2]

    G, p = polynomial_ring(Nemo.ZZ, :p) #in honour of panagiotiani

    L=sum([ l[i]*p^(i-1) for i in 1:t+1])
    mis=roots(L)
    println(mis)
    Exp=factorprime(mis,A)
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
    ###PROBLEM FOR LAURENT SEE FURTHER
    tmp=det(map(a -> evaluate(a, vals), Mat))
    println(tmp)
    return tmp
end

function find_det(G,R)
    extra= alexprocess(G,gens(R))
    G = [[ e*extra for e in r] for r in G]
    bt=benortiwari([SymDet,G], gens(R))
    return bt/extra^length(G)
end


