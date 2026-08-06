#BEN-OR TIWARI FOR T SPARSE POLYNOMIALS

using AbstractAlgebra
using Nemo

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
    Exponents=fill([0],t)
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
    U=[A[j]^i for i in 1:2*t, j in 1:nvars] #interpolation points

    Values=[evaluate(blackbox,U[i,:]) for i in 1:2*t]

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
    Exp=factorprime(mis,A)
    M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
    values=-Values[1:t]
    Helper=hcat(M,values)
    M=matrix(Nemo.ZZ,t,t+1,Helper)
    ais=nullspace(M)[2]
    
    return sum( [ Int(ais[i])* prod([ vars[j]^Exp[i][j] for j in 1:nvars ]) for i in 1:t])

end
