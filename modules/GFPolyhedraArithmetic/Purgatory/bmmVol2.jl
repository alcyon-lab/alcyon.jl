using Symbolics
using LinearAlgebra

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
    n=length(A)
    Exponents=fill(0,n)
    for i in 1:n
        count=0
        while mis%A[i]==0
            count+=1
            mis/=A[i]
        end
        Exponents[i]=count
    end
    return Exponents
end

function find_det(G, vars)
    G=reduce(hcat,G) #turns G into a normal matrix
    nvars =length(vars)
    A=findprime(nvars)

    D1=Dict()
    for i in 1:nvars
        D1[vars[i]]=1
    end
    #Substitution, then turn Num into Int, then turn into BigInt
    V1=big.(Symbolics.value.(substitute.(G,(D1,))))

    D2=Dict()
    for i in 1:nvars
        D2[vars[i]]=A[i]
    end
    #Substitution, then turn Num into Int, then turn into BigInt
    V2=big.(Symbolics.value.(substitute.(G,(D2,))))

    #Values=[det(V1),det(V2)]
    #println(Values)
    println(det(V2))
    println(det(V1))
    mis=det(V2)/det(V1)
    println(mis)
    Exp=factorprime(mis,A)
    println("Exp=")
    
    return Exp

end
