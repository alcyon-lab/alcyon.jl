using Nemo
using Primes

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
    #println("Enter Loop")
    #count=1
    while degree(R_1)>=n
        #println("Trial ", count)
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
        #count+=1
    end
    d=max(degree(V_1),1+degree(R_1))
    P=0
    for i in 0:degree(V_1)
        P+=coeff(V_1,i)*z^(d-i)
    end
    #println("The polynomial is: ",P)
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

function BerlekampMasseyKalt2(Values)
    t=length(Values)
    Values=BigInt.(Values)
    L_prev = [1]
    B_prev= []
    deg_prev=0
    D=1
 #    println("enter loop")
    for step in 1:t
        println("WE ARE AT STEP ",step)
        D_cur=Values[step]
        if step>1 && deg_prev>0
            D_cur+=sum(L_prev[end-i]*Values[step-i] for i in 1:deg_prev)
        end
        #println("The current discrepency is: ",D_cur)
        if D_cur==0
            L_cur=copy(L_prev)
            #println("The updated L is: ",L_cur)
            B_shifted = vcat(B_prev,0)
            B_cur=copy(B_shifted)
            #println("The updated B is: ",B_cur)
            deg_cur=deg_prev
            #println("The degree stays the same")
        elseif D_cur!=0 && 2*deg_prev<step
            #println("Case 2deg<r")
            B_cur=copy(L_prev)
            #println("The updated B is: ",B_cur)
            B_shifted = vcat(B_prev,0)
            #println(B_prev,B_shifted,L_prev)
            deg_cur=step-deg_prev
            L_prev=vcat(fill(0,deg_cur+1-length(L_prev)),L_prev)
            L_cur=L_prev-((D_cur//D).*vcat(fill(0,length(L_prev)-length(B_shifted)),B_shifted))
            #println("The updated degree is: ",deg_cur)
            D=D_cur
        elseif D_cur!=0 && 2*deg_prev>=step
            #println("Case 2deg>=r")
            B_shifted = vcat(B_prev,0)
            #println(B_shifted)
            L_cur=L_prev-((D_cur//D).*vcat(fill(0,length(L_prev)-length(B_shifted)),B_shifted))
            #println("The updated L is: ",L_cur)
            B_cur=copy(B_shifted)
            #println("The updated B is: ",B_cur)
            deg_cur=deg_prev
            #println("The updated degree is: ",deg_cur)
        end
        B_prev=B_cur
        #println("The previous minimal polynomial is: ",B_prev)
        if B_prev==[0]
            B_prev=[]
        end
        L_prev=L_cur
        #println("The updated minimal polynomial is: ",L_cur)
        deg_prev=deg_cur
    end
    return L_prev
end 

function benortiwari(Values,vars, t=1,method="Basic")

    nvars=length(vars)
    mis=[]
    if Values==fill(0,2*t)
        return 0
    elseif method=="Basic"
        V=[Values[i+j-1] for i in 1:t,j in 1:t]
        Vtemp=matrix(Nemo.ZZ,t,t,V)
        t=rank(Vtemp)
        println("The actual rank is ",t)
        V=V[1:t,1:t]
        S=[Values[t+i] for i in :1:t]
        #println("The V matrix is ",V)
        V=hcat(V,S)
        V=matrix(Nemo.ZZ,t,t+1,V)
        #println("The extended V matrix is: ",V)
        l=nullspace(V)[2]
        #println("The nullspace of V is: ",l)
        #println(typeof(l))
        G,p=polynomial_ring(QQ,:p)
        #println("We did it")
        L=sum([l[i]*p^(i-1) for i in 1:t+1])
        println("The polynomial L is: ",L)
        mis=roots(L)
    elseif method=="BM"
        L=BerlekampMassey2(Values)
        println("The polynomial is: ",L)
        println("ok")
        t=degree(L)
        println(t)
        mis=roots(L)
    elseif method=="BMK"
        L_help=BerlekampMasseyKalt2(Values)
        println("ok")
        t=length(L_help)-1
        println(t)
        G,p=polynomial_ring(QQ,:p)
        L=sum(L_help[i]*p^(i-1) for i in 1:t+1)
        mis=roots(L)
        println("The polynomial L is: ",L)
    end
    println("The integer roots of the polynomial are: ",mis)
    Exp=[Primes.factor(BigInt(numerator(i))) for i in mis]
    println("The exponents are: ",Exp)
    M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
    values=-Values[1:t]
    Helper=hcat(M,values)
    M=matrix(Nemo.ZZ,t,t+1,Helper)
    ais=nullspace(M)[2]
    return sum( [ Int(ais[i])* prod([ vars[j]^Exp[i][A[j]] for j in 1:nvars ]) for i in 1:t])
end
