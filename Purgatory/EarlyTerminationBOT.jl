using Nemo
using Primes
using Random

function BerlekampMassey2(Values, nonzero)
    L_prev = [1]
    B_prev= []
    deg_prev=0
    D=1
    t=1 #predicted t
    counter=0
    step=0
 #    println("enter loop")
    while nonzero>counter
        step+=1
        println("WE ARE AT STEP ",step)
        D_cur=Values[step]
        if step>1 && deg_prev>0
            D_cur+=sum(L_prev[end-i]*Values[step-i] for i in 1:deg_prev)
        end
        println("The current discrepency is: ",D_cur)
        if D_cur==0
            L_cur=copy(L_prev)
            println("The updated L is: ",L_cur)
            B_shifted = vcat(B_prev,0)
            B_cur=copy(B_shifted)
            println("The updated B is: ",B_cur)
            deg_cur=deg_prev
            if 2*deg_cur<step
                counter+=1
                println("We encountered ",counter," consecutive nonzero discrepences")
            end
            println("The degree stays the same")
        elseif D_cur!=0 && 2*deg_prev<step
            println("Case 2deg<r")
            counter=0
            B_cur=copy(L_prev)
            println("The updated B is: ",B_cur)
            B_shifted = vcat(B_prev,0)
            println(B_prev,B_shifted,L_prev)
            deg_cur=step-deg_prev
            L_prev=vcat(fill(0,deg_cur+1-length(L_prev)),L_prev)
            L_cur=L_prev-((D_cur//D)*vcat(fill(0,length(L_prev)-length(B_shifted)),B_shifted))
            println("The updated degree is: ",deg_cur)
            D=D_cur
        elseif D_cur!=0 && 2*deg_prev>=step
            println("Case 2deg>=r")
            counter=0
            B_shifted = vcat(B_prev,0)
            println(B_shifted)
            L_cur=L_prev-((D_cur//D)*vcat(fill(0,length(L_prev)-length(B_shifted)),B_shifted))
            println("The updated L is: ",L_cur)
            B_cur=copy(B_shifted)
            println("The updated B is: ",B_cur)
            deg_cur=deg_prev
            println("The updated degree is: ",deg_cur)
        end
        B_prev=B_cur
        println("The previous minimal polynomial is: ",B_prev)
        if B_prev==[0]
            B_prev=[]
        end
        L_prev=L_cur
        println("The updated minimal polynomial is: ",L_cur)
        deg_prev=deg_cur
    end
    return L_prev
end 

function FactorExp(mis,A)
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

function benortiwari(blackbox,vars,nonzero)

    nvars =length(vars)
    A=[BigInt(1)//rand(BigInt(1):BigInt(10^nvars)) for i in 1:nvars]
    while !allunique(A)
        A=[BigInt(1)//rand(BigInt(1):BigInt(10^nvars)) for i in 1:nvars]
    end
    U=[A[j]^i for i in 0:1, j in 1:nvars]
    println("The points of interpolation are: ",U)
    (points,dummy)=size(U)
    Values=[evaluate(blackbox,U[i,:]) for i in 1:2]
    #println("The Values are: ",Values)
    println(typeof(Values))
    L_prev = [1]
    B_prev= []
    deg_prev=0
    D=1
    t=1 #predicted t
    counter=0
    step=0
 #    println("enter loop")
    while nonzero>counter
        step+=1
        println("WE ARE AT STEP ",step)
        D_cur=Values[step]
        if step>1 && deg_prev>0
            D_cur+=sum(L_prev[end-i]*Values[step-i] for i in 1:deg_prev)
        end
        println("The current discrepency is: ",D_cur)
        if D_cur==0
            L_cur=copy(L_prev)
            println("The updated L is: ",L_cur)
            B_shifted = vcat(B_prev,0)
            B_cur=copy(B_shifted)
            println("The updated B is: ",B_cur)
            deg_cur=deg_prev
            if 2*deg_cur<step
                counter+=1
                println("We encountered ",counter," consecutive nonzero discrepences")
            end
            println("The degree stays the same")
        elseif D_cur!=0 && 2*deg_prev<step
            println("Case 2deg<r")
            counter=0
            B_cur=copy(L_prev)
            println("The updated B is: ",B_cur)
            B_shifted = vcat(B_prev,0)
            deg_cur=step-deg_prev
            L_prev=vcat(fill(0,deg_cur+1-length(L_prev)),L_prev)
            L_cur=L_prev-((D_cur//D).*vcat(fill(0,length(L_prev)-length(B_shifted)),B_shifted))
            println("The updated degree is: ",deg_cur)
            D=D_cur
        elseif D_cur!=0 && 2*deg_prev>=step
            println("Case 2deg>=r")
            counter=0
            B_shifted = vcat(B_prev,0)
            L_cur=L_prev-((D_cur//D).*vcat(fill(0,length(L_prev)-length(B_shifted)),B_shifted))
            println("The updated L is: ",L_cur)
            B_cur=copy(B_shifted)
            println("The updated B is: ",B_cur)
            deg_cur=deg_prev
            println("The updated degree is: ",deg_cur)
        end
        U=vcat(U,permutedims([A[j]^points for j in 1:nvars]))
        points+=1
        Values=vcat(Values,evaluate(blackbox,U[end,:]))
        B_prev=B_cur
        println("The previous minimal polynomial is: ",B_prev)
        if B_prev==[0]
            B_prev=[]
        end
        L_prev=L_cur
        println("The updated minimal polynomial is: ",L_cur)
        deg_prev=deg_cur
    end
    println("The points of interpolation are: ",U)
    println("The values are: ",Values)
    println("The inverse of the minimal polynomial is: ",L_prev)
    t=length(L_prev)-1
    println("The probable t is: ",t)
    G,p=polynomial_ring(QQ,:p)
    L=sum(L_prev[i]*p^(i-1) for i in 1:t+1)
    println("The polynomial L is: ",L)
    mis=roots(L)
    println("The numbers for every variable are: ",A)
    println("The integer roots of the polynomial are: ",mis)
    Exponents=fill([0],t)
    for i in 1:t
        number=mis[i]
        Temp=fill(0,nvars)
        for j in 1:nvars
            count=0
            println("The number is: ",number)
            while numerator(number/A[j])!==numerator(number)*denominator(A[j]) && denominator(number/A[j])!=numerator(A[j])*denominator(number) && number!=1
                count=count+1
                println("Exponent count is: ",count)
                number=number/A[j]
                println("The new number is: ",number)
            end
            Temp[j]=count
        end
        Exponents[i]=Temp
    end
    println("The exponents are: ",Exponents)
    M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
    values=-Values[1:t]
    Helper=hcat(M,values)
    M=matrix(Nemo.QQ,t,t+1,Helper)
    ais=nullspace(M)[2]
    println("The ais are: ",ais)
    return sum( [ ais[i]* prod([ vars[j]^Exponents[i][j] for j in 1:nvars ]) for i in 1:t])
end

R, (x, y,z) = polynomial_ring(Nemo.QQ, [:x, :y, :z]);
f=256*x^14+31+25*z+x*y
println(benortiwari(f,gens(R),2))