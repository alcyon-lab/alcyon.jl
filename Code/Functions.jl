using Nemo
using Primes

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

function generating_number_of_monomials_det(blackbox,nvars,t=50,zero_=1)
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
        V=vcat(V,[values[i+j-1] for i in t_max+1:t, j in 1:t_max])
        #println("Update rows: ",V)
        V=hcat(V,[values[i+j-1] for i in 1:t, j in t_max+1:t])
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

    return t, Values[1:2*t], V[1:t,1:t], A
end

function generating_number_of_monomials_rank(blackbox,nvars,t=50,zero_=1)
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
        V=vcat(V,[values[i+j-1] for i in t_max+1:t, j in 1:t_max])
        #println("Update rows: ",V)
        V=hcat(V,[values[i+j-1] for i in 1:t, j in t_max+1:t])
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
