using Nemo
using Primes

### Functions for binary search
function binary_det(Mat,min_,max_)
    # max ---> 0
    # min ---> =/= 0
    while max_-min_>1
        mid_=min_+floor(Int,(max_-min_)/2)
        if Nemo.det(Mat[1:mid_,1:mid_])==0
            max_=mid_
        else
            min_=mid_
        end
    end
    return min_
end

function binary_det_recur(Mat,min_,max_)
    # max ---> 0
    # min ---> =/= 0
    if max_-min_>1
        mid_=min_+floor(Int,(max_-min_)/2)
        if Nemo.det(Mat[1:mid_,1:mid_])==0
            max_=mid_
        else
            min_=mid_
        end
        return binary_det_recur(Mat,min_,max_)
    else
        return min_
    end
end

###HANKEL MATRIX IMPLEMENTATION
###Find k:=exact number of monomials with DETERMINANT
#Saves points U
function number_of_monomials_det(blackbox,nvars,t=50,zero_=1)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[A[j]^i for i in 1:2*t-1,j in 1:nvars]
    #println("The points of interpolation are: ",U)
    Values=[blackbox(U[i,:]) for i in 1:2*t-1]
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(Nemo.QQ,t,t,V)
    counter=0
    t_max=t #max size of matrix, 2*t_max max size of values

    if Nemo.det(Vtemp)==0
        counter=1

        t=binary_det(Vtemp,1,t_max) #last non zero determinant
        
        if t_max < t+zero_
            U=vcat(U,[A[j]^i for i in t_max:2*(t+zero_)-1, j in 1:nvars])
            Values=vcat(Values,[blackbox(U[i,:]) for i in t_max:2*(t+zero_)-1])
            V=vcat(V,[Values[i+j-1] for i in t_max+1:t+zero_, j in 1:t_max])
            V=hcat(V,[Values[i+j-1] for i in 1:t+zero_, j in t_max+1:t+zero_])
            Vtemp=matrix(Nemo.QQ,t+zero_,t+zero_,V)
            t_max=t+zero_
        end

        for i in 2:zero_
            if Nemo.det(Vtemp[1:t+i,1:t+i])==0
                counter+=1
            end
        end

    end
    t_min=t

    while counter<zero_

        t=2*t_max
        U=vcat(U,[A[j]^i for i in t:2*t-1, j in 1:nvars])
        Values=vcat(Values,[blackbox(U[i,:]) for i in t:2*t-1])
        V=vcat(V,[Values[i+j-1] for i in t_max+1:t, j in 1:t_max])
        #println("Update rows: ",V)
        V=hcat(V,[Values[i+j-1] for i in 1:t, j in t_max+1:t])
        #println("Update columns: ",V)
        Vtemp=matrix(Nemo.QQ,t,t,V)
        t_max=t

        if Nemo.det(Vtemp)==0
            counter=1

            t=binary_det(Vtemp,t_min,t_max)

            if t_max < t+zero_
                U=vcat(U,[A[j]^i for i in t_max:2*(t+zero_)-1, j in 1:nvars])
                Values=vcat(Values,[blackbox(U[i,:]) for i in t_max:2*(t+zero_)-1])
                V=vcat(V,[Values[i+j-1] for i in t_max+1:t+zero_, j in 1:t_max])
                V=hcat(V,[Values[i+j-1] for i in 1:t+zero_, j in t_max+1:t+zero_])
                Vtemp=matrix(Nemo.QQ,t+zero_,t+zero_,V)
                t_max=t+zero_
            end

            for i in 2:zero_
                if Nemo.det(Vtemp[1:t+i,1:t+i])==0
                    counter+=1
                end
            end

        end
        t_min=t

    end

    if 2*t>length(Values)
        Values=vcat(Values,[blackbox([A[j]^(2*t) for j in 1:nvars])])
    end

    return t, Values[1:2*t], V[1:t,1:t]
end
#Does not save points U
function number_of_monomials_det2(blackbox,nvars,t=50,zero_=1)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[1 for i in 1:nvars]
    Values=fill(0,2*t-1)

    for i in 1:2*t-1
        U=U.*A
        Values[i]=blackbox(U)
    end
    
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(Nemo.QQ,t,t,V)
    counter=0
    t_max=t #max size of matrix, 2*t_max max size of values

    if Nemo.det(Vtemp)==0
        counter=1

        t=binary_det(Vtemp,1,t_max) #last non zero determinant
        
        if t_max < t+zero_
            for i in t_max:2*(t+zero_)-1
                U=U.*A
                Values=vcat(Values,[blackbox(U)])
            end
            V=vcat(V,[Values[i+j-1] for i in t_max+1:t+zero_, j in 1:t_max])
            V=hcat(V,[Values[i+j-1] for i in 1:t+zero_, j in t_max+1:t+zero_])
            Vtemp=matrix(Nemo.QQ,t+zero_,t+zero_,V)
            t_max=t+zero_
        end

        for i in 2:zero_
            if Nemo.det(Vtemp[1:t+i,1:t+i])==0
                counter+=1
            end
        end

    end
    t_min=t

    while counter<zero_

        t=2*t_max
        Values=vcat(Values,fill(0,t))
        for i in t:2*t-1
            U=U.*A
            Values[i]=blackbox(U)
        end
        V=vcat(V,[Values[i+j-1] for i in t_max+1:t, j in 1:t_max])
        #println("Update rows: ",V)
        V=hcat(V,[Values[i+j-1] for i in 1:t, j in t_max+1:t])
        #println("Update columns: ",V)
        Vtemp=matrix(Nemo.QQ,t,t,V)
        t_max=t

        if Nemo.det(Vtemp)==0
            counter=1

            t=binary_det(Vtemp,t_min,t_max)

            if t_max < t+zero_
                for i in t_max:2*(t+zero_)-1
                    U=U.*A
                    Values=vcat(Values,[blackbox(U)])
                end
                V=vcat(V,[Values[i+j-1] for i in t_max+1:t+zero_, j in 1:t_max])
                V=hcat(V,[Values[i+j-1] for i in 1:t+zero_, j in t_max+1:t+zero_])
                Vtemp=matrix(Nemo.QQ,t+zero_,t+zero_,V)
                t_max=t+zero_
            end

            for i in 2:zero_
                if Nemo.det(Vtemp[1:t+i,1:t+i])==0
                    counter+=1
                end
            end

        end
        t_min=t

    end

    if 2*t>length(Values)
        Values=vcat(Values,[blackbox(U.*A)])
    end

    return t, Values[1:2*t], V[1:t,1:t]
end
###Find k:=exact number of monomials with RANK
#Saves points U
function number_of_monomials_rank(blackbox,nvars,t=50,zero_=1)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[A[j]^i for i in 1:2*t-1,j in 1:nvars]
    #println("The points of interpolation are: ",U)
    Values=[blackbox(U[i,:]) for i in 1:2*t-1]
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(Nemo.QQ,t,t,V)
    counter=0
    t_max=t #max size of matrix, 2*t_max max size of values
    t=Nemo.rank(Vtemp)

    if t<t_max
        counter=1
        
        if t_max < t+zero_
            U=vcat(U,[A[j]^i for i in t_max:2*(t+zero_)-1, j in 1:nvars])
            Values=vcat(Values,[blackbox(U[i,:]) for i in t_max:2*(t+zero_)-1])
            V=vcat(V,[Values[i+j-1] for i in t_max+1:t+zero_, j in 1:t_max])
            V=hcat(V,[Values[i+j-1] for i in 1:t+zero_, j in t_max+1:t+zero_])
            Vtemp=matrix(Nemo.QQ,t+zero_,t+zero_,V)
            t_max=t+zero_
        end

        for i in 2:zero_
            if Nemo.rank(Vtemp[1:t+i,1:t+i])==t
                counter+=1
            end
        end

    end

    while counter<zero_

        t=2*t_max
        U=vcat(U,[A[j]^i for i in t:2*t-1, j in 1:nvars])
        Values=vcat(Values,[blackbox(U[i,:]) for i in t:2*t-1])
        V=vcat(V,[Values[i+j-1] for i in t_max+1:t, j in 1:t_max])
        #println("Update rows: ",V)
        V=hcat(V,[Values[i+j-1] for i in 1:t, j in t_max+1:t])
        #println("Update columns: ",V)
        Vtemp=matrix(Nemo.QQ,t,t,V)
        t_max=t
        t=Nemo.rank(Vtemp)

        if t<t_max
            counter=1

            if t_max < t+zero_
                U=vcat(U,[A[j]^i for i in t_max:2*(t+zero_)-1, j in 1:nvars])
                Values=vcat(Values,[blackbox(U[i,:]) for i in t_max:2*(t+zero_)-1])
                V=vcat(V,[Values[i+j-1] for i in t_max+1:t+zero_, j in 1:t_max])
                V=hcat(V,[Values[i+j-1] for i in 1:t+zero_, j in t_max+1:t+zero_])
                Vtemp=matrix(Nemo.QQ,t+zero_,t+zero_,V)
                t_max=t+zero_
            end

            for i in 2:zero_
                if Nemo.rank(Vtemp[1:t+i,1:t+i])==t
                    counter+=1
                end
            end

        end

    end

    if 2*t>length(Values)
        Values=vcat(Values,[blackbox([A[j]^(2*t) for j in 1:nvars])])
    end

    return t, Values[1:2*t], V[1:t,1:t], A
end 
#Does not save points U
function number_of_monomials_rank2(blackbox,nvars,t=50,zero_=1)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[1 for i in 1:nvars]
    Values=fill(0,2*t-1)

    for i in 1:2*t-1
        U=U.*A
        Values[i]=blackbox(U)
    end
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(Nemo.QQ,t,t,V)
    counter=0
    t_max=t #max size of matrix, 2*t_max max size of values
    t=Nemo.rank(Vtemp)

    if t<t_max
        counter=1
        
        if t_max < t+zero_
            for i in t_max:2*(t+zero_)-1
                U=U.*A
                Values=vcat(Values,[blackbox(U)])
            end
            V=vcat(V,[Values[i+j-1] for i in t_max+1:t+zero_, j in 1:t_max])
            V=hcat(V,[Values[i+j-1] for i in 1:t+zero_, j in t_max+1:t+zero_])
            Vtemp=matrix(Nemo.QQ,t+zero_,t+zero_,V)
            t_max=t+zero_
        end

        for i in 2:zero_
            if Nemo.rank(Vtemp[1:t+i,1:t+i])==t
                counter+=1
            end
        end

    end

    while counter<zero_

        t=2*t_max
        Values=vcat(Values,fill(0,t))
        for i in t:2*t-1
            U=U.*A
            Values[i]=blackbox(U)
        end
        V=vcat(V,[Values[i+j-1] for i in t_max+1:t, j in 1:t_max])
        #println("Update rows: ",V)
        V=hcat(V,[Values[i+j-1] for i in 1:t, j in t_max+1:t])
        #println("Update columns: ",V)
        Vtemp=matrix(Nemo.QQ,t,t,V)
        t_max=t
        t=Nemo.rank(Vtemp)

        if t<t_max
            counter=1

            if t_max < t+zero_
                for i in t_max:2*(t+zero_)-1
                    U=U.*A
                    Values=vcat(Values,[blackbox(U)])
                end
                V=vcat(V,[Values[i+j-1] for i in t_max+1:t+zero_, j in 1:t_max])
                V=hcat(V,[Values[i+j-1] for i in 1:t+zero_, j in t_max+1:t+zero_])
                Vtemp=matrix(Nemo.QQ,t+zero_,t+zero_,V)
                t_max=t+zero_
            end

            for i in 2:zero_
                if Nemo.rank(Vtemp[1:t+i,1:t+i])==t
                    counter+=1
                end
            end

        end

    end

    if 2*t>length(Values)
        Values=vcat(Values,[blackbox(U.*A)])
    end

    return t, Values[1:2*t], V[1:t,1:t], A
end 

function generating_monomials(Values,Q,A)
    nvars=length(A)
    t=floor(Int,length(Values)/2)
    is_poly=true
    if sum(isinteger.(Values))<2*t
        is_poly=false
        Values=[Values[i]*Q([A[j]^i for j in 1:nvars]) for i in 1:2*t]
    end
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    S=[Values[t+i] for i in 1:t]
    V=hcat(V,S)
    Vtemp=matrix(Nemo.QQ,t,t+1,V)
    l=Nemo.nullspace(Vtemp)[2]
    G,p=polynomial_ring(Nemo.QQ,:p)
    L=sum([l[i]*p^(i-1) for i in 1:t+1])
    mis=roots(L)
    Exp=[Primes.factor(BigInt(numerator(i))) for i in mis]
    ExpD=[Primes.factor(BigInt(denominator(i))) for i in mis]
    Exponents=[ (is_empty(Exp[i][A[j]]) ? 0 : Exp[i][A[j]] ) - (is_empty(ExpD[i]) ? 0 : ExpD[i][A[j]] ) for i in 1:t, j in 1:nvars ]
    return Exponents, is_poly, mis
end

function generating_coefficients(mis,Values)
    t=length(mis)
    M=[mis[j]^i for i in 1:t, j in 1:t]
    Helper=hcat(M,-Values[1:t])
    M=matrix(Nemo.QQ,t,t+1,Helper)
    ais=nullspace(M)[2]
    return ais[1:t,1]
end

###Find k:=exact number of monomials AND Λ:=minimal polynomial with BERLEKAMP-MASSEY
###LIST VERSION
#Saves points U
function number_of_monomials_bm_list(blackbox,nvars,t=50,zero_=1)
    nvars=length(vars)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[A[j]^i for i in 1:2*t,j in 1:nvars]
    #println("The points of interpolation are: ",U)
    points=1
    Values=[blackbox(U)]
    U=permutedims(U)
    #println("The Values are: ",Values)
    #println(typeof(Values))
    l=[]
    t=0
    U=vcat(U,permutedims([A[j]^points for j in 1:nvars]))
    points+=1
    Values=vcat(Values,evaluate(blackbox,U[end,:]))
    L_prev = QQ.([1])
    B_prev= QQ.([])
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
    println("The type of the list is: ",typeof(L_prev))
    return t,l,Values
end