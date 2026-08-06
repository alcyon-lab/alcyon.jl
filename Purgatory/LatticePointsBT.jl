#Counting Lattice Points/Monomials Of Generating Function (coeff=1)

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

function countlatpoints(blackbox,ring)

    K=fraction_field(ring)
    vars=gens(ring)
    #We need 2t-1
    nvars =length(vars)
    A=findprime(nvars)
    U=permutedims([A[j] for j in 1:nvars]) #zero division if vars=1
    println(U)
    Values=[evaluate(blackbox,U[1,:])]
    println(Values)
    if Values[1]==0
        search=false
        t=0
    else 
        search=true
        t=1
        V=[Values[i+j-1] for i in 1:t,j in 1:t]
    end

    while search
        t+=1 #t=2
        println("Checking for t=",t)
        U=vcat(U,[A[j]^i for i in 2*t-2:2*t-1, j in 1:nvars])
        println("New points of interpolation: ",U)
        Values=vcat(Values,[evaluate(blackbox,U[i,:]) for i in 2*t-2:2*t-1])
        println("New Values: ",Values)
        #V=[Values[i+j-1] for i in 1:t,j in 1:t]
        V=vcat(V,permutedims([Values[i] for i in t:2*t-2]))
        println("Update rows: ",V)
        V=hcat(V,[Values[i] for i in t:2*t-1])
        println("Update columns: ",V)
        Vtemp=matrix(Nemo.QQ,t,t,V)
        println("New matrix V: ",V)
        println("The rank is: ",rank(Vtemp))
        if rank(Vtemp)!=t
            search= false
            t-=1
            println("Final t= ",t)
        end
    end
    return t
end
