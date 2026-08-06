#BEN-OR TIWARI FOR t SPARSE POLYNOMIALS
using Primes
using Nemo 
using LinearAlgebraX

function isdet0(A)

    m=maximum(A)
    n=max(size(A,1),size(A,2))
    pr=n*log(n*m)
    P=[nextprime(13,i) for i in 1:Int(ceil(pr))]
    for p in P
        Fp = GF(p)
        M = matrix(Fp, A)
        if Nemo.det(M)!=0
            println(Nemo.det(M),p)
            return false
        end  
    end
    return true
end

function BerlekampMassey2(Values)
    G,z=polynomial_ring(QQ,:z)
    n=div(length(Values),2)
    R_0=z^(2*n)
    R_1=sum(Values[i]*z^(i-1) for i in 1:2*n)
    u_0=1
    u_1=leading_coefficient(R_1)
    R_1=R_1/u_1
    # println("The gcd of R_0: ",gcd_n0)
    #println("The gcd of R_1: ",gcd_n1)
    # R_0=(R_0/gcd_n0)*lcm_d0
    #R_1=(R_1/gcd_n1)*lcm_d1
  #  println("ok")
    V_0=G(0)
    V_1=G(1/u_1)
    println("Enter Loop")
    count=1
    while degree(R_1)>=n
        println("Trial ", count)
        (Q,R)=divrem(R_0,R_1)
     #   println(typeof(R_0))
      #  println(typeof(R_1))
       # println("R_0 is: ",R_0)
       # println("R_1 is: ", R_1)
        u=leading_coefficient(R)
        V=V_0-Q*V_1
     #   println("The polynomial is: ",V)
        u_0=u_1
        u_1=u
        V_0=V_1
        V_1=V/u_1
        R_0=R_1
        R_1=R/u_1
        count+=1
    end
    d=max(degree(V_1),1+degree(R_1))
    P=0
    for i in 0:degree(V_1)
        P+=coeff(V_1,i)*z^(d-i)
    end
    println("The polynomial is: ",P)
    return P/leading_coefficient(P)
end

function BerlekampMassey(Values)

    G,z=polynomial_ring(QQ,:z)
    n=div(length(Values),2)
    R_0=z^(2*n)
    R_1=sum(Values[i]*z^(i-1) for i in 1:2*n)
 #    println("ok")
    V_0=G(0)
    V_1=G(1)
 #    println("Enter Loop")
    count=1

    while degree(R_1)>=n
        println("Trial ", count)
       # gcd_n0=gcd([numerator(coeff(R_0,i)) for i in 0:degree(R_0)])
       # gcd_n1=gcd([numerator(coeff(R_1,i)) for i in 0:degree(R_1)])
        #lcm_d0=lcm([denominator(coeff(R_0,i)) for i in 0:degree(R_0)])
        #lcm_d1=lcm([denominator(coeff(R_1,i)) for i in 0:degree(R_1)])
       # println("The gcd of R_0: ",gcd_n0)
        #println("The gcd of R_1: ",gcd_n1)
       # R_0=(R_0/gcd_n0)*lcm_d0
        #R_1=(R_1/gcd_n1)*lcm_d1
        (Q,R)=divrem(R_0,R_1)
     #   println(typeof(R_0))
     #   println(typeof(R_1))
      #  println("R_0 is: ",R_0)
       # println("R_1 is: ", R_1)
        V=V_0-Q*V_1
     #   println("The polynomial is: ",V)
      #  V_1=V_1/leading_coefficient(V_1)
      #  V=V/leading_coefficient(V)
      #  R_1=R_1/leading_coefficient(R_1)
      #  R_0=R_0/leading_coefficient(R_0)
        V_0=V_1
        V_1=V
        R_0=R_1
        R_1=R
        count+=1
    end
    d=max(degree(V_1),1+degree(R_1))
    P=0
    for i in 0:degree(V_1)
        P+=coeff(V_1,i)*z^(d-i)
    end
    println("The polynomial is: ",P)
    return P/leading_coefficient(P)
end

function BerlekampMasseyKalt(Values)
    t=length(Values)
    Values=BigInt.(Values)
    L_prev = zeros(BigInt, t + 1)
    B_prev= zeros(BigInt, t + 1)
    L_prev[t+1]=1
    deg_prev=0
    D=1
 #    println("enter loop")
    for r in 1:t
        println("WE ARE AT STEP ",r)
        D_cur=Values[r]
        if r>1 && deg_prev>0
            D_cur+=sum(L_prev[t+1-i]*Values[r-i] for i in 1:deg_prev)
        end
        println("The current discrepency is: ",D_cur)
        if D_cur==0
            L_cur=copy(L_prev)
 #            println("The updated L is: ",L_cur)
            B_shifted = vcat(B_prev[2:end],0)
            B_cur=copy(B_shifted)
 #            println("The updated B is: ",B_cur)
            deg_cur=deg_prev
            println("The updated degree is: ",deg_cur)
        elseif D_cur!=0 && 2*deg_prev<r
 #            println("Case 2deg<r")
            B_cur=copy(L_prev)
 #            println("The updated B is: ",B_cur)
            B_shifted = vcat(B_prev[2:end],0)
            L_cur=L_prev-((D_cur//D)*B_shifted)
           # println("The updated L is: ",L_cur)
            deg_cur=r-deg_prev
 #            println("The updated degree is: ",deg_cur)
            D=D_cur
        elseif D_cur!=0 && 2*deg_prev>=r
 #            println("Case 2deg>=r")
            B_shifted = vcat(B_prev[2:end],0)
            L_cur=L_prev-((D_cur//D)*B_shifted)
 #            println("The updated L is: ",L_cur)
            B_cur=copy(B_shifted)
 #            println("The updated B is: ",B_cur)
            deg_cur=deg_prev
 #            println("The updated degree is: ",deg_cur)
        end
        B_prev=B_cur
        L_prev=L_cur
        println("The updated L is: ",L_cur)
        println(gcd(denominator.(L_prev)))
        deg_prev=deg_cur
    end
    index_=findfirst(!iszero,L_prev)
    return L_prev[index_:end]
end

function benortiwari(blackbox,vars, t=1,method="Basic")

    nvars =length(vars)
    A=[nextprime(1,i) for i in 1:nvars]
    U=[A[j]^i for i in 0:2*t-1, j in 1:nvars] #interpolation points
 #    println(U)
 #    println(typeof(U))

    Values=[Nemo.ZZ(evaluate(blackbox,U[i,:])) for i in 1:2*t]
    
 #   println("The Values are: ",Values)
 #   println(typeof(Values))

    if Values==fill(0,2*t)
        return 0
    elseif method=="Basic"
        V=[Values[i+j-1] for i in 1:t,j in 1:t]
        Vtemp=matrix(Nemo.ZZ,t,t,V)
        println("The rank is: ",rank(Vtemp))
        t_actual=t
        for i in t:-1:1
            println(i," ",i-rank(Vtemp[1:i,1:i]))
            if !isdet0(V[1:i,1:i])
                t_actual=i
                break
            end
        end
        t=t_actual
        println("The actual rank is ",t)
        V=V[1:t,1:t]
        S=[Values[t+i] for i in :1:t]
  #      println("The V matrix is ",V)
        V=hcat(V,S)
        V=matrix(Nemo.ZZ,t,t+1,V)
 #        println("The extended V matrix is: ",V)
        l=nullspace(V)[2]
 #        println("The nullspace of V is: ",l)
 #        println(typeof(l))
        
        G, p = polynomial_ring(Nemo.ZZ, :p) #in honour of panagiotiani
 #        println("We did it")
        
        L=sum([l[i]*p^(i-1) for i in 1:t+1])

    elseif method=="BM"
        L=BerlekampMassey2(Values)
        println("The polynomial is: ",L)
        println("ok")
        t=degree(L)
        println(t)
    elseif method=="BMK"
        L_help=BerlekampMasseyKalt(Values)
        println("ok")
        t=length(L_help)-1
        println(t)
        G,p=polynomial_ring(QQ,:p)
        L=sum(L_help[i]*p^(i-1) for i in 1:t+1)

    end
    
 #    println("The polynomial L is: ",L)
    mis=roots(L)
 #    println("The integer roots of the polynomial are: ",mis)
    Exp=[Primes.factor(Int(numerator(i))) for i in mis]
 #    println("The exponents are: ",Exp)
    M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
    values=-Values[1:t]
    Helper=hcat(M,values)
    M=matrix(Nemo.ZZ,t,t+1,Helper)
    ais=nullspace(M)[2]
    return sum( [ Int(ais[i])* prod([ vars[j]^Exp[i][A[j]] for j in 1:nvars ]) for i in 1:t])

end
