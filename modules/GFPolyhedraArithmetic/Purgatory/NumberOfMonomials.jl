#A function that finds an approximation of the number of monomials
#If the coefficients are positive it finds the exact number of monomials
using LinearAlgebraX
using Nemo

function number_of_monomials(blackbox,A,nonzero=1,method="Basic")
    nvars=length(A)
    U=[1 for j in 1:nvars]
    #println("The points of interpolation are: ",U)
    points=1
    Values=[evaluate(blackbox,U)]
    U=permutedims(U)
    #println("The Values are: ",Values)
    #println(typeof(Values))
    l=[]
    if method=="BMK"
        U=vcat(U,permutedims([A[j]^points for j in 1:nvars]))
        points+=1
        Values=vcat(Values,evaluate(blackbox,U[end,:]))
        L_prev = [1]
        B_prev= []
        deg_prev=0
        D=1
        t=1 #predicted t
        counter=0
        step=0
        #println("enter loop")
        while nonzero>counter
            step+=1
            #println("WE ARE AT STEP ",step)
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
                if 2*deg_cur<step
                    counter+=1
                    #println("We encountered ",counter," consecutive nonzero discrepences")
                end
                #println("The degree stays the same")
            elseif D_cur!=0 && 2*deg_prev<step
                #println("Case 2deg<r")
                counter=0
                B_cur=copy(L_prev)
                #println("The updated B is: ",B_cur)
                B_shifted = vcat(B_prev,0)
                deg_cur=step-deg_prev
                L_prev=vcat(fill(0,deg_cur+1-length(L_prev)),L_prev)
                L_cur=L_prev-((D_cur//D).*vcat(fill(0,length(L_prev)-length(B_shifted)),B_shifted))
                #println("The updated degree is: ",deg_cur)
                D=D_cur
            elseif D_cur!=0 && 2*deg_prev>=step
                #println("Case 2deg>=r")
                counter=0
                B_shifted = vcat(B_prev,0)
                L_cur=L_prev-((D_cur//D).*vcat(fill(0,length(L_prev)-length(B_shifted)),B_shifted))
                #println("The updated L is: ",L_cur)
                B_cur=copy(B_shifted)
                #println("The updated B is: ",B_cur)
                deg_cur=deg_prev
                #println("The updated degree is: ",deg_cur)
            end
            U=vcat(U,permutedims([A[j]^points for j in 1:nvars]))
            points+=1
            Values=vcat(Values,evaluate(blackbox,U[end,:]))
            B_prev=B_cur
            #println("The previous minimal polynomial is: ",B_prev)
            if B_prev==[0]
                B_prev=[]
            end
            L_prev=L_cur
            #println("The updated minimal polynomial is: ",L_cur)
            deg_prev=deg_cur
        end
        t=length(L_prev)-1
        l=reverse(L_prev)
    elseif method=="Basic"
        counter=0
        t=1
        if Values[1]==0
            counter+=1
        end
        V=Values
        while counter<nonzero
            t+=1 #t=2
            #println("Checking for t=",t)
            U=vcat(U,[A[j]^i for i in 2*t-3:2*t-2, j in 1:nvars])
            #println("New points of interpolation: ",U)
            Values=vcat(Values,[evaluate(blackbox,U[i,:]) for i in 2*t-2:2*t-1])
            #println("New Values: ",Values)
            #V=[Values[i+j-1] for i in 1:t,j in 1:t]
            V=vcat(V,permutedims([Values[i] for i in t:2*t-2]))
            #println("Update rows: ",V)
            V=hcat(V,[Values[i] for i in t:2*t-1])
            #println("Update columns: ",V)
            #println("New matrix V: ",V)
            #println("The rank is: ",rank(Vtemp))
            if rankx(V)!=t
                counter+=1
            end
        end
        t=t-counter
        V=V[1:t,1:t]
        S=[Values[t+i] for i in 1:t]
        #println("The V matrix is ",V)
        V=hcat(V,S)
        #println("The extended V matrix is: ",V)
        l=nullspacex(V)[2]
    end
    return t,l,Values
end

function number_of_monomials_nemo(blackbox,A,nonzero=1)
    nvars=length(A)
    U=[1 for j in 1:nvars]
    #println("The points of interpolation are: ",U)
    points=1
    Values=[evaluate(blackbox,U)]
    U=permutedims(U)
    #println("The Values are: ",Values)
    #println(typeof(Values))
    l=[]
    counter=0
    t=1
    if Values[1]==0
        counter+=1
    end
    V=Values
    while counter<nonzero
        t+=1 #t=2
        #println("Checking for t=",t)
        U=vcat(U,[A[j]^i for i in 2*t-3:2*t-2, j in 1:nvars])
        #println("New points of interpolation: ",U)
        Values=vcat(Values,[evaluate(blackbox,U[i,:]) for i in 2*t-2:2*t-1])
        #println("New Values: ",Values)
        #V=[Values[i+j-1] for i in 1:t,j in 1:t]
        V=vcat(V,permutedims([Values[i] for i in t:2*t-2]))
        #println("Update rows: ",V)
        V=hcat(V,[Values[i] for i in t:2*t-1])
        #println("Update columns: ",V)
        Vtemp=matrix(Nemo.QQ,t,t,V)
        #println("New matrix V: ",V)
        #println("The rank is: ",rank(Vtemp))
        if Nemo.rank(Vtemp)!=t
            counter+=1
        end
    end
    t=t-counter
    V=V[1:t,1:t]
    S=[Values[t+i] for i in 1:t]
    #println("The V matrix is ",V)
    V=hcat(V,S)
    Vtemp=matrix(Nemo.QQ,t,t+1,V)
    #println("The extended V matrix is: ",V)
    l=Nemo.nullspace(Vtemp)[2]
    return t,l,Values
end

function known_number_of_monomials(blackbox,A,t,method="Basic")
    nvars=length(A)
    U=[BigInt(A[j])^i for i in 0:2*t-1, j in 1:nvars]
    Values=[evaluate(blackbox,U[i,:]) for i in 1:2*t]
    l=[]
    if Values==fill(0,2*t)
        return 0
    elseif method=="Basic"
        V=[Values[i+j-1] for i in 1:t,j in 1:t]
        t=rankx(V)
        #println("The actual rank is ",t)
        V=V[1:t,1:t]
        S=[Values[t+i] for i in 1:t]
        #println("The V matrix is ",V)
        V=hcat(V,S)
        #println("The extended V matrix is: ",V)
        l=nullspacex(V)
        #println("The nullspace of V is: ",l)
        #println(typeof(l))
    elseif method=="BM"
        G,z=polynomial_ring(QQ,:z)
        R_0=z^(2*t)
        R_1=sum(Values[i]*z^(i-1) for i in 1:2*t)
        u_0=1
        u_1=leading_coefficient(R_1)
        R_1=R_1/u_1
        # println("The gcd of R_0: ",gcd_n0)
        #println("The gcd of R_1: ",gcd_n1)
        #println("ok")
        V_0=G(0)
        V_1=G(1/u_1)
        #println("Enter Loop")
        #count=1
        while degree(R_1)>=t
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
        l=collect(coefficients(P))
        #println("The polynomial is: ",l)
        #println("ok")
        t=length(l)-1
    elseif method=="BMK"
        L_prev = [1]
        B_prev= []
        deg_prev=0
        D=1
        r=length(Values)
     #   println("enter loop")
        for step in 1:r
            #println("WE ARE AT STEP ",step)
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
        l=L_prev
        t=length(l)-1
        #println("The polynomial L is: ",l)
    end
    return t,l,Values
end

function known_number_of_monomials_nemo(blackbox,A,t)
    nvars=length(A)
    U=[BigInt(A[j])^i for i in 0:2*t-1, j in 1:nvars]
    Values=[evaluate(blackbox,U[i,:]) for i in 1:2*t]
    l=[]
    if Values==fill(0,2*t)
        return 0
    end
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(Nemo.QQ,t,t,V)
    t=Nemo.rank(Vtemp)
    #println("The actual rank is ",t)
    V=V[1:t,1:t]
    S=[Values[t+i] for i in 1:t]
    #println("The V matrix is ",V)
    V=hcat(V,S)
    Vtemp=matrix(Nemo.QQ,t,t+1,V)
    #println("The extended V matrix is: ",V)
    l=Nemo.nullspace(Vtemp)[2]
    #println("The nullspace of V is: ",l)
    #println(typeof(l))
    return t,l,Values
end

function number_of_monomials_faster(blackbox,A,nonzero=1,method="Nemo")
    nvars=length(A)
    U=[1 for j in 1:nvars]
    println("The points of interpolation are: ",U)
    Values=[evaluate(blackbox,U)]
    U=permutedims(U)
    println("The Values are: ",Values)
    l=[]
    t=1
    t_old=1
    r=0
    counter=0
    V=Values
    if method=="Nemo"
        println("enter loop")
        while counter<nonzero
            t=2*t_old
            println("Checking for t=",t)
            U=vcat(U,[A[j]^i for i in t-1:2*t-2, j in 1:nvars])
            println("New points of interpolation: ",U)
            Values=vcat(Values,[evaluate(blackbox,U[i,:]) for i in t:2*t-1])
            #println("New Values: ",Values)
            #V=[Values[i+j-1] for i in 1:t,j in 1:t]
            V=vcat(V,[Values[i+j-1] for i in t_old+1:t, j in 1:t_old])
            #println("Update rows: ",V)
            V=hcat(V,[Values[i+j-1] for i in 1:t, j in t_old+1:t])
            #println("Update columns: ",V)
            Vtemp=matrix(Nemo.QQ,t,t,V)
            #println("New matrix V: ",V)
            #println("The rank is: ",rank(Vtemp))
            r=Nemo.rank(Vtemp)
            t_old=t
            if r!=t
                counter=t-r
            end
        end
        t=r
        V=V[1:t,1:t]
        S=[Values[t+i] for i in 1:t]
        #println("The V matrix is ",V)
        V=hcat(V,S)
        Vtemp=matrix(Nemo.QQ,t,t+1,V)
        #println("The extended V matrix is: ",V)
        l=Nemo.nullspace(Vtemp)[2]
    elseif method=="X"
        while counter<nonzero
            t=2*t_old
            #println("Checking for t=",t)
            U=vcat(U,[A[j]^i for i in t-1:2*t-2, j in 1:nvars])
            #println("New points of interpolation: ",U)
            Values=vcat(Values,[evaluate(blackbox,U[i,:]) for i in t:2*t-1])
            #println("New Values: ",Values)
            #V=[Values[i+j-1] for i in 1:t,j in 1:t]
            V=vcat(V,[Values[i+j-1] for i in t_old+1:t, j in 1:t_old])
            #println("Update rows: ",V)
            V=hcat(V,[Values[i+j-1] for i in 1:t, j in t_old+1:t])
            #println("Update columns: ",V)
            #println("New matrix V: ",V)
            r=rankx(V)
            #println("The rank is: ",rank(Vtemp))
            t_old=t
            if r!=t
                counter=t-r
            end
        end
        t=r
        V=V[1:t,1:t]
        S=[Values[t+i] for i in 1:t]
        #println("The V matrix is ",V)
        V=hcat(V,S)
        #println("The extended V matrix is: ",V)
        l=nullspacex(V)[2]
    end
    return t,l,Values
end
