using Symbolics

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

function find_det(G, vars)

    nvars =length(vars)
    A=findprime(nvars)

    D1=Dict()
    for i in 1:nvars
        println(i,vars[i])
        D1[vars[i]]=1
    end

    V1=[[Symbolics.value(substitute(ee,D1)) for ee in rr] for rr in G]
    #V1=map(xx-> Symbolics.value(xx),substitute(G, D1))
    println(typeof(V1))

    D2=Dict()
    for i in 1:nvars
        D2[vars[i]]=A[i]^2
    end
    V2=[[Symbolics.value(substitute(ee,D2)) for ee in rr] for rr in G]
    println(typeof(V2))
    println(typeof(Symbolics.value(V2[1][1])))
    Values=[det(matrix(V1)),det(matrix(V2))]
    println(Values)
    V=matrix(AbstractAlgebra.ZZ,1,2,Values)
    println(V)
    l=nullspace(V)[2]
    println("l=",l)
    Exp=factorprime(l[1],A)
    println("Exp=")
    
    return Exp

end

