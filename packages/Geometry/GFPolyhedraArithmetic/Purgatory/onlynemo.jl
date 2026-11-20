#BEN-OR TIWARI FOR t SPARSE POLYNOMIALS
 
using Nemo #necessary for roots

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

function benortiwari(blackbox,vars, t=1)

    nvars =length(vars)
    A=findprime(nvars)
    U=[A[j]^i for i in 0:2*t-1, j in 1:nvars] #interpolation points
    println(U)
    println(typeof(U))

    Values=[evaluate(blackbox,U[i,:]) for i in 1:2*t]
    println(Values)
    println(typeof(Values))

    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(Nemo.QQ,t,t,V)
    t=rank(Vtemp)
    println("The actual rank is ",t)
    if t==0
        return 0
    else
        V=V[1:t,1:t]
        S=[Values[t+i] for i in :1:t]
        println("The V matrix is ",V)
        V=hcat(V,S)
        V=matrix(Nemo.QQ,t,t+1,V)
        println("The extended V matrix is: ",V)
        l=nullspace(V)[2]
        println("The nullspace of V is: ",l)
        println(typeof(l))
        
        G, p = polynomial_ring(Nemo.ZZ, :p) #in honour of panagiotiani
        println("We did it")
        
        L=sum([ numerator(l[i])*p^(i-1) for i in 1:t+1])
        println("The polynomial L is: ",L)
        mis=roots(L)
        println("The integer roots of the polynomial are: ",mis)
        Exp=factorprime(mis,A)
        println("The exponents are: ",Exp)
        M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
        values=-Values[1:t]
        Helper=hcat(M,values)
        M=matrix(Nemo.ZZ,t,t+1,Helper)
        ais=nullspace(M)[2]
        return sum( [ Int(ais[i])* prod([ vars[j]^Exp[i][j] for j in 1:nvars ]) for i in 1:t])
    end

end 
using Primes
using Nemo 

function benortiwari(blackbox,vars, t=1)
    nvars =length(vars)
    A=[nextprime(1,i) for i in 1:nvars]
    U=[A[j]^i for i in 0:2*t-1, j in 1:nvars] #interpolation points
    println(U)
    println(typeof(U))
    Values=[evaluate(blackbox,U[i,:]) for i in 1:2*t]
    println("The Values are: ",Values)
    println(typeof(Values))
    if Values==fill(0,2*t)
        return 0
    end
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(Nemo.ZZ,t,t,V)
    t_actual=t
    for i in t:-1:1
        if rank(Vtemp[1:i,1:i])!=i
            t_actual-=1
        end
    end
    t=t_actual
    println("The actual rank is ",t)
    V=V[1:t,1:t]
    S=[Values[t+i] for i in :1:t]
    println("The V matrix is ",V)
    V=hcat(V,S)
    V=matrix(Nemo.ZZ,t,t+1,V)
    println("The extended V matrix is: ",V)
    l=nullspace(V)[2]
    println("The nullspace of V is: ",l)
    println(typeof(l))  
    G, p = polynomial_ring(Nemo.ZZ, :p) #in honour of panagiotiani
    println("We did it")    
    L=sum([l[i]*p^(i-1) for i in 1:t+1])
    println("The polynomial L is: ",L)
    mis=roots(L)
    println("The integer roots of the polynomial are: ",mis)
    Exp=[Primes.factor(Int(i)) for i in mis]
    println("The exponents are: ",Exp)
    M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
    values=-Values[1:t]
    Helper=hcat(M,values)
    M=matrix(Nemo.ZZ,t,t+1,Helper)
    ais=nullspace(M)[2]
    return sum( [ Int(ais[i])* prod([ vars[j]^Exp[i][A[j]] for j in 1:nvars ]) for i in 1:t])
end