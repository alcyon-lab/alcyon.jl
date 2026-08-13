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
    # println("Type of values: ",typeof(Values[1]))
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(Nemo.QQ,t,t,V)
    counter=0
    t_max=t #max size of matrix, 2*t_max max size of values
    # println("Starting t is: ",t_max)
    # println("CHECKING INITIAL CONDITIONS")
    if Nemo.det(Vtemp)==0
        # println("Encountered zero determinant")
        counter=1
        t=binary_det(Vtemp,1,t_max) #last non zero determinant
        # println("Last non zero determinant is at t: ",t)
        if t_max < t+zero_
            U=vcat(U,[A[j]^i for i in 2*t_max:2*(t+zero_)-1, j in 1:nvars])
            Values=vcat(Values,[blackbox(U[i,:]) for i in 2*t_max:2*(t+zero_)-1])
            # println("The values are: ",Values)
            V=vcat(V,[Values[i+j-1] for i in t_max+1:t+zero_, j in 1:t_max])
            V=hcat(V,[Values[i+j-1] for i in 1:t+zero_, j in t_max+1:t+zero_])
            Vtemp=matrix(Nemo.QQ,t+zero_,t+zero_,V)
            t_max=t+zero_
            # println("Need for bigger sized matrix, t_max: ",t_max)
            # println(Vtemp)
        end
        # println("Check counter")
        for i in 2:zero_
            # println("Inside for loop")
            if Nemo.det(Vtemp[1:t+i,1:t+i])==0
                counter+=1
                # println("Counter: ",counter)
            end
        end
        # println("Max t is: ",t_max)

    end
    t_min=t
    # println("Encountered zeroes: ",counter)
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
            # println("The t is: ",t)
            if t_max < t+zero_
                U=vcat(U,[A[j]^i for i in 2*t_max:2*(t+zero_)-1, j in 1:nvars])
                Values=vcat(Values,[blackbox(U[i,:]) for i in 2*t_max:2*(t+zero_)-1])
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
    # println("This is t: ",t)
    return t, Values[1:2*t], V[1:t,1:t]
end
#Does not save points U
function number_of_monomials_det2(blackbox,nvars,t=50,zero_=1)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[1 for i in 1:nvars]
    Values=Vector{Any}(undef,2*t-1)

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
            for i in 2*t_max:2*(t+zero_)-1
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
        Values=vcat(Values,Vector{Any}(undef,t))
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
                for i in 2*t_max:2*(t+zero_)-1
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
            U=vcat(U,[A[j]^i for i in 2*t_max:2*(t+zero_)-1, j in 1:nvars])
            Values=vcat(Values,[blackbox(U[i,:]) for i in 2*t_max:2*(t+zero_)-1])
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
        println("checking for t= ",t)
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
                U=vcat(U,[A[j]^i for i in 2*t_max:2*(t+zero_)-1, j in 1:nvars])
                Values=vcat(Values,[blackbox(U[i,:]) for i in 2*t_max:2*(t+zero_)-1])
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
    Values=Vector{Any}(undef,2*t-1)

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
            for i in 2*t_max:2*(t+zero_)-1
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
        Values=vcat(Values,Vector{Any}(undef,t))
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
                for i in 2*t_max:2*(t+zero_)-1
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
function number_of_monomials_bm_list(blackbox,nvars,zero_=1)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[A[j] for j in 1:nvars]
    #println("The points of interpolation are: ",U)
    Values=[blackbox(U)]
    U=permutedims(U)
    #println("The Values are: ",Values)
    L = QQ.([1])
    B= QQ.([])
    deg_=0
    D=1
    counter=0
    step=0
    #println("enter loop")
    while zero_>counter
        step+=1
        #println("WE ARE AT STEP ",step)
        D_cur=Values[step]
        if step>1 && deg_>0
            D_cur+=sum(L[end-i]*Values[step-i] for i in 1:deg_)
        end
        #println("The current discrepancy is: ",D_cur)
        if D_cur==0
            #println("The updated L is: ",L)
            B=vcat(B,0)
            #println("The updated B is: ",B)
            if 2*deg_<step
                counter+=1
                #println("We encountered ",counter," consecutive nonzero discrepancies")
            end
            #println("The degree stays the same")
        elseif D_cur!=0 && 2*deg_<step
            #println("Case 2deg<r")
            counter=0
            deg_=step-deg_
            B_shifted = vcat(B,0)
            B=L
            #println("The updated B is: ",B_)
            L=vcat(fill(0,deg_+1-length(L)),L)-((D_cur//D).*vcat(fill(0,deg_+1-length(B_shifted)),B_shifted))
            #println("The updated degree is: ",deg_)
            D=D_cur
        elseif D_cur!=0 && 2*deg_>=step
            #println("Case 2deg>=r")
            counter=0
            B=vcat(B,0)
            L=L-((D_cur//D).*vcat(fill(0,deg_+1-length(B)),B))
            #println("The updated L is: ",L)
            #println("The updated B is: ",B)
            #println("The updated degree is: ",deg_)
        end
        U=vcat(U,permutedims([A[j]^(step+1) for j in 1:nvars]))
        Values=vcat(Values,[blackbox(U[end,:])])
        #println("The previous minimal polynomial is: ",B)
        if B==[0]
            B=[]
        end
        #println("The updated minimal polynomial is: ",L)
    end
    t=length(L)-1
    return t,reverse(L),Values[1:2*t]
end
#Does not save points U
function number_of_monomials_bm_list2(blackbox,nvars,zero_=1)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=A
    Values=[blackbox(U)]
    #println("The Values are: ",Values)
    L = QQ.([1])
    B= QQ.([])
    deg_=0
    D=1
    counter=0
    step=0
    #println("enter loop")
    while zero_>counter
        step+=1
        #println("WE ARE AT STEP ",step)
        D_cur=Values[step]
        if step>1 && deg_>0
            D_cur+=sum(L[end-i]*Values[step-i] for i in 1:deg_)
        end
        #println("The current discrepancy is: ",D_cur)
        if D_cur==0
            #println("The updated L is: ",L)
            B=vcat(B,0)
            #println("The updated B is: ",B)
            if 2*deg_<step
                counter+=1
                #println("We encountered ",counter," consecutive nonzero discrepancies")
            end
            #println("The degree stays the same")
        elseif D_cur!=0 && 2*deg_<step
            #println("Case 2deg<r")
            counter=0
            deg_=step-deg_
            B_shifted = vcat(B,0)
            B=L
            #println("The updated B is: ",B_)
            L=vcat(fill(0,deg_+1-length(L)),L)-((D_cur//D).*vcat(fill(0,deg_+1-length(B_shifted)),B_shifted))
            #println("The updated degree is: ",deg_)
            D=D_cur
        elseif D_cur!=0 && 2*deg_>=step
            #println("Case 2deg>=r")
            counter=0
            B=vcat(B,0)
            L=L-((D_cur//D).*vcat(fill(0,deg_+1-length(B)),B))
            #println("The updated L is: ",L)
            #println("The updated B is: ",B)
            #println("The updated degree is: ",deg_)
        end
        U=U.*A
        Values=vcat(Values,[blackbox(U)])
        #println("The previous minimal polynomial is: ",B)
        if B==[0]
            B=[]
        end
        #println("The updated minimal polynomial is: ",L)
    end
    t=length(L)-1
    return t,reverse(L),Values[1:2*t]
end
###POLYNOMIAL VERSION
#Saves points U
function number_of_monomials_bm_pol(blackbox,nvars,zero_=1)
    R,x = polynomial_ring(Nemo.QQ,"x")
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[A[j] for j in 1:nvars]
    #println("The points of interpolation are: ",U)
    Values=[blackbox(U)]
    U=permutedims(U)
    #println("The Values are: ",Values)
    L = R(1)
    B= R(0)
    deg_=0
    D=1
    counter=0
    step=0
    #println("enter loop")
    while zero_>counter
        step+=1
        #println("WE ARE AT STEP ",step)
        coeff=coefficients(L)
        D_cur=sum(coeff[i]*Values[step-i] for i in 0:deg_)
        #println("The current discrepancy is: ",D_cur)
        if D_cur==0
            #println("The updated L is: ",L)
            B=x*B
            #println("The updated B is: ",B)
            if 2*deg_<step
                counter+=1
                #println("We encountered ",counter," consecutive nonzero discrepancies")
            end
            #println("The degree stays the same")
        elseif D_cur!=0 && 2*deg_<step
            #println("Case 2deg<r")
            counter=0
            deg_=step-deg_
            B_shifted = x*B
            B=L
            #println("The updated B is: ",B_)
            L=L-(D_cur//D)*B_shifted
            
            #println("The updated degree is: ",deg_)
            D=D_cur
        elseif D_cur!=0 && 2*deg_>=step
            #println("Case 2deg>=r")
            counter=0
            B=x*B
            L=L-(D_cur//D)*B
            #println("The updated L is: ",L)
            #println("The updated B is: ",B)
            #println("The updated degree is: ",deg_)
        end
        U=vcat(U,permutedims([A[j]^(step+1) for j in 1:nvars]))
        Values=vcat(Values,[blackbox(U[end,:])])
        #println("The previous minimal polynomial is: ",B)
        #println("The updated minimal polynomial is: ",L)
    end
    t=length(L)-1
    return t,reverse(L),Values[1:2*t]
end
#Does not save points U
function number_of_monomials_bm_pol2(blackbox,nvars,zero_=1)
    R,x = polynomial_ring(Nemo.QQ,"x")
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[A[j] for j in 1:nvars]
    #println("The points of interpolation are: ",U)
    Values=[blackbox(U)]
    #println("The Values are: ",Values)
    L = R(1)
    B= R(0)
    deg_=0
    D=1
    counter=0
    step=0
    #println("enter loop")
    while zero_>counter
        step+=1
        #println("WE ARE AT STEP ",step)
        coeff=coefficients(L)
        D_cur=sum(coeff[i]*Values[step-i] for i in 0:deg_)
        #println("The current discrepancy is: ",D_cur)
        if D_cur==0
            #println("The updated L is: ",L)
            B=x*B
            #println("The updated B is: ",B)
            if 2*deg_<step
                counter+=1
                #println("We encountered ",counter," consecutive nonzero discrepancies")
            end
            #println("The degree stays the same")
        elseif D_cur!=0 && 2*deg_<step
            #println("Case 2deg<r")
            counter=0
            deg_=step-deg_
            B_shifted = x*B
            B=L
            #println("The updated B is: ",B_)
            L=L-(D_cur//D)*B_shifted
            
            #println("The updated degree is: ",deg_)
            D=D_cur
        elseif D_cur!=0 && 2*deg_>=step
            #println("Case 2deg>=r")
            counter=0
            B=x*B
            L=L-(D_cur//D)*B
            #println("The updated L is: ",L)
            #println("The updated B is: ",B)
            #println("The updated degree is: ",deg_)
        end
        U=U.*A
        Values=vcat(Values,[blackbox(U)])
        #println("The previous minimal polynomial is: ",B)
        #println("The updated minimal polynomial is: ",L)
    end
    t=length(L)-1
    return t,reverse(L),Values[1:2*t]
end

###POLYNOMIAL VERSION MULTIPLY L BY D
#Saves points U
# function number_of_monomials_bm_pol3(blackbox,nvars,zero_=1)
#     R,x = polynomial_ring(Nemo.QQ,"x")
#     A=[BigInt(nextprime(1,i)) for i in 1:nvars]
#     U=[A[j] for j in 1:nvars]
#     #println("The points of interpolation are: ",U)
#     Values=[blackbox(U)]
#     U=permutedims(U)
#     #println("The Values are: ",Values)
#     L = R(1)
#     B= R(0)
#     deg_=0
#     D=1
#     counter=0
#     step=0
#     #println("enter loop")
#     while zero_>counter
#         step+=1
#         #println("WE ARE AT STEP ",step)
#         coeff=coefficients(L)
#         D_cur=sum(coeff[i]*Values[step-i] for i in 0:deg_)
#         #println("The current discrepancy is: ",D_cur)
#         if D_cur==0
#             #println("The updated L is: ",L)
#             B=x*B
#             #println("The updated B is: ",B)
#             if 2*deg_<step
#                 counter+=1
#                 #println("We encountered ",counter," consecutive nonzero discrepancies")
#             end
#             #println("The degree stays the same")
#         elseif D_cur!=0 && 2*deg_<step
#             #println("Case 2deg<r")
#             counter=0
#             deg_=step-deg_
#             B_shifted = x*B
#             B=L
#             #println("The updated B is: ",B_)
#             L=D*L-D_cur*B_shifted
            
#             #println("The updated degree is: ",deg_)
#             D=D_cur
#         elseif D_cur!=0 && 2*deg_>=step
#             #println("Case 2deg>=r")
#             counter=0
#             B=x*B
#             L=D*L-D_cur*B
#             #println("The updated L is: ",L)
#             #println("The updated B is: ",B)
#             #println("The updated degree is: ",deg_)
#         end
#         U=vcat(U,permutedims([A[j]^(step+1) for j in 1:nvars]))
#         Values=vcat(Values,[blackbox(U[end,:])])
#         #println("The previous minimal polynomial is: ",B)
#         #println("The updated minimal polynomial is: ",L)
#     end
#     L=L/coefficients(L)[0]
#     t=length(L)-1
#     return t,reverse(L),Values[1:2*t]
# end
#Does not save points U
# function number_of_monomials_bm_pol4(blackbox,nvars,zero_=1)
#     R,x = polynomial_ring(Nemo.QQ,"x")
#     A=[BigInt(nextprime(1,i)) for i in 1:nvars]
#     U=[A[j] for j in 1:nvars]
#     #println("The points of interpolation are: ",U)
#     Values=[blackbox(U)]
#     #println("The Values are: ",Values)
#     L = R(1)
#     B= R(0)
#     deg_=0
#     D=1
#     counter=0
#     step=0
#     #println("enter loop")
#     while zero_>counter
#         step+=1
#         #println("WE ARE AT STEP ",step)
#         coeff=coefficients(L)
#         D_cur=sum(coeff[i]*Values[step-i] for i in 0:deg_)
#         #println("The current discrepancy is: ",D_cur)
#         if D_cur==0
#             #println("The updated L is: ",L)
#             B=x*B
#             #println("The updated B is: ",B)
#             if 2*deg_<step
#                 counter+=1
#                 #println("We encountered ",counter," consecutive nonzero discrepancies")
#             end
#             #println("The degree stays the same")
#         elseif D_cur!=0 && 2*deg_<step
#             #println("Case 2deg<r")
#             counter=0
#             deg_=step-deg_
#             B_shifted = x*B
#             B=L
#             #println("The updated B is: ",B_)
#             L=D*L-D_cur*B_shifted
            
#             #println("The updated degree is: ",deg_)
#             D=D_cur
#         elseif D_cur!=0 && 2*deg_>=step
#             #println("Case 2deg>=r")
#             counter=0
#             B=x*B
#             L=D*L-D_cur*B
#             #println("The updated L is: ",L)
#             #println("The updated B is: ",B)
#             #println("The updated degree is: ",deg_)
#         end
#         U=U.*A
#         Values=vcat(Values,[blackbox(U)])
#         #println("The previous minimal polynomial is: ",B)
#         #println("The updated minimal polynomial is: ",L)
#     end
#     L=L/coefficients(L)[0]
#     t=length(L)-1
#     return t,reverse(L),Values[1:2*t]
# end
###POLYNOMIAL VERSION BREAK UP D_cur//D
#Saves points U
function number_of_monomials_bm_pol3(blackbox,nvars,zero_=1)
    R,x = polynomial_ring(Nemo.QQ,"x")
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[A[j] for j in 1:nvars]
    #println("The points of interpolation are: ",U)
    Values=[blackbox(U)]
    U=permutedims(U)
    #println("The Values are: ",Values)
    L = R(1)
    B= R(0)
    deg_=0
    D=1
    counter=0
    step=0
    #println("enter loop")
    while zero_>counter
        step+=1
        #println("WE ARE AT STEP ",step)
        coeff=coefficients(L)
        D_cur=sum(coeff[i]*Values[step-i] for i in 0:deg_)
        #println("The current discrepancy is: ",D_cur)
        if D_cur==0
            #println("The updated L is: ",L)
            B=x*B
            #println("The updated B is: ",B)
            if 2*deg_<step
                counter+=1
                #println("We encountered ",counter," consecutive nonzero discrepancies")
            end
            #println("The degree stays the same")
        elseif D_cur!=0 && 2*deg_<step
            #println("Case 2deg<r")
            counter=0
            deg_=step-deg_
            B_shifted = x*B
            B=L
            #println("The updated B is: ",B_)
            temp=D_cur//D
            L=denominator(temp)*L-numerator(temp)*B_shifted
            
            #println("The updated degree is: ",deg_)
            D=D_cur
        elseif D_cur!=0 && 2*deg_>=step
            #println("Case 2deg>=r")
            counter=0
            B=x*B
            temp=D_cur//D
            L=denominator(temp)*L-numerator(temp)*B
            #println("The updated L is: ",L)
            #println("The updated B is: ",B)
            #println("The updated degree is: ",deg_)
        end
        U=vcat(U,permutedims([A[j]^(step+1) for j in 1:nvars]))
        Values=vcat(Values,[blackbox(U[end,:])])
        #println("The previous minimal polynomial is: ",B)
        #println("The updated minimal polynomial is: ",L)
    end
    L=L/coefficients(L)[0]
    t=length(L)-1
    return t,reverse(L),Values[1:2*t]
end
#Does not save points U
function number_of_monomials_bm_pol4(blackbox,nvars,zero_=1)
    R,x = polynomial_ring(Nemo.QQ,"x")
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[A[j] for j in 1:nvars]
    #println("The points of interpolation are: ",U)
    Values=[blackbox(U)]
    #println("The Values are: ",Values)
    L = R(1)
    B= R(0)
    deg_=0
    D=1
    counter=0
    step=0
    #println("enter loop")
    while zero_>counter
        step+=1
        #println("WE ARE AT STEP ",step)
        coeff=coefficients(L)
        D_cur=sum(coeff[i]*Values[step-i] for i in 0:deg_)
        #println("The current discrepancy is: ",D_cur)
        if D_cur==0
            #println("The updated L is: ",L)
            B=x*B
            #println("The updated B is: ",B)
            if 2*deg_<step
                counter+=1
                #println("We encountered ",counter," consecutive nonzero discrepancies")
            end
            #println("The degree stays the same")
        elseif D_cur!=0 && 2*deg_<step
            #println("Case 2deg<r")
            counter=0
            deg_=step-deg_
            B_shifted = x*B
            B=L
            #println("The updated B is: ",B_)
            temp=D_cur//D
            L=denominator(temp)*L-numerator(temp)*B_shifted
            
            #println("The updated degree is: ",deg_)
            D=D_cur
        elseif D_cur!=0 && 2*deg_>=step
            #println("Case 2deg>=r")
            counter=0
            B=x*B
            temp=D_cur//D
            L=denominator(temp)*L-numerator(temp)*B
            #println("The updated L is: ",L)
            #println("The updated B is: ",B)
            #println("The updated degree is: ",deg_)
        end
        U=U.*A
        Values=vcat(Values,[blackbox(U)])
        #println("The previous minimal polynomial is: ",B)
        #println("The updated minimal polynomial is: ",L)
    end
    L=L/coefficients(L)[0]
    t=length(L)-1
    return t,reverse(L),Values[1:2*t]
end

