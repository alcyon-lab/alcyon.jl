# Sparse interpolation of black-box polynomials (Ben-Or–Tiwari): the number of monomials by
# Hankel determinants / ranks and by Berlekamp–Massey, the monomials and the coefficients.
#
# Part of alcyon.Algebra.Polynomials (module file packages/Algebra/Polynomials/Polynomials.jl).
# Authors and origin:
#  - Betsani (git name; the email suggests Eugenia Betsani) and Zafeirakis Zafeirakopoulos,
#    GFPolyhedraArithmetic (https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic),
#    Code/Functions.jl: everything up to the line "alcyon API" below (this file is that one,
#    moved with git mv in consolidation step 4). The black box `f(pt)` is evaluated at the
#    powers (p_1^i, …, p_n^i) of the first primes; the monomial x^a then corresponds to the
#    root p^a of the minimal polynomial of the sequence of values (Laurent monomials to
#    rational roots).
#  - Code/MatrixBOT.jl (same authors): benortiwari (Ben-Or–Tiwari with a known number of
#    monomials over the integers, black box `[f, data]`), in sparse_determinants.jl (now
#    determinants.jl) from consolidation step 4 until the reorganization by concept. Bugs fixed
#    in consolidation step 4: it used `AbstractAlgebra.ZZ` without importing AbstractAlgebra,
#    read the prime factorizations at the index j instead of the prime A[j], and assumed that
#    the null vector of the coefficient system ends with 1 (it is now normalized).
#  - Consolidation step 4 (2026): Nemo/Primes calls qualified (the code was written with
#    `using Nemo`, and alcyon.Algebra.Polynomials has its own `coefficients` and
#    `polynomial_ring`); the functions are otherwise unchanged (reorganization by concept: the
#    progress output of number_of_monomials_rank is removed). The alcyon API at the end
#    (`berlekamp_massey`, `ben_or_tiwari`, `sparse_interpolation`, `interpolation_points`)
#    is new; it is built on these functions.
#
# Functions of GFPolyhedraArithmetic (number of monomials t of a black box in nvars variables;
# `zero_` consecutive zero discrepancies / determinants end the search):
#   number_of_monomials_det, _det2      Hankel determinants, binary search (binary_det)
#   number_of_monomials_rank, _rank2    Hankel ranks
#   number_of_monomials_bm_list, _list2, _pol, _pol2, _pol3, _pol4
#                                       Berlekamp–Massey (list / Nemo polynomial versions;
#                                       "2" and "4": the points are not stored)
#   generating_monomials(values, Q, A)  the roots of the minimal polynomial -> exponents
#   generating_coefficients(mis, values) the coefficients (transposed Vandermonde system)
#   benortiwari(blackbox, vars, t)      Ben-Or–Tiwari with t known (Code/MatrixBOT.jl)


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
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
    U=[A[j]^i for i in 1:2*t-1,j in 1:nvars]
    #println("The points of interpolation are: ",U)
    Values=[blackbox(U[i,:]) for i in 1:2*t-1]
    # println("Type of values: ",typeof(Values[1]))
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=Nemo.matrix(Nemo.QQ,t,t,V)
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
            Vtemp=Nemo.matrix(Nemo.QQ,t+zero_,t+zero_,V)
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
        Vtemp=Nemo.matrix(Nemo.QQ,t,t,V)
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
                Vtemp=Nemo.matrix(Nemo.QQ,t+zero_,t+zero_,V)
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
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
    U=[1 for i in 1:nvars]
    Values=Vector{Any}(undef,2*t-1)

    for i in 1:2*t-1
        U=U.*A
        Values[i]=blackbox(U)
    end
    
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=Nemo.matrix(Nemo.QQ,t,t,V)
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
            Vtemp=Nemo.matrix(Nemo.QQ,t+zero_,t+zero_,V)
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
        Vtemp=Nemo.matrix(Nemo.QQ,t,t,V)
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
                Vtemp=Nemo.matrix(Nemo.QQ,t+zero_,t+zero_,V)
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
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
    U=[A[j]^i for i in 1:2*t-1,j in 1:nvars]
    #println("The points of interpolation are: ",U)
    Values=[blackbox(U[i,:]) for i in 1:2*t-1]
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=Nemo.matrix(Nemo.QQ,t,t,V)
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
            Vtemp=Nemo.matrix(Nemo.QQ,t+zero_,t+zero_,V)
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
        # (reorganization by concept: the progress output `println("checking for t= ",t)` is
        # removed; find_det / sparse_determinant call this function)
        U=vcat(U,[A[j]^i for i in t:2*t-1, j in 1:nvars])
        Values=vcat(Values,[blackbox(U[i,:]) for i in t:2*t-1])
        V=vcat(V,[Values[i+j-1] for i in t_max+1:t, j in 1:t_max])
        #println("Update rows: ",V)
        V=hcat(V,[Values[i+j-1] for i in 1:t, j in t_max+1:t])
        #println("Update columns: ",V)
        Vtemp=Nemo.matrix(Nemo.QQ,t,t,V)
        t_max=t
        t=Nemo.rank(Vtemp)

        if t<t_max
            counter=1

            if t_max < t+zero_
                U=vcat(U,[A[j]^i for i in 2*t_max:2*(t+zero_)-1, j in 1:nvars])
                Values=vcat(Values,[blackbox(U[i,:]) for i in 2*t_max:2*(t+zero_)-1])
                V=vcat(V,[Values[i+j-1] for i in t_max+1:t+zero_, j in 1:t_max])
                V=hcat(V,[Values[i+j-1] for i in 1:t+zero_, j in t_max+1:t+zero_])
                Vtemp=Nemo.matrix(Nemo.QQ,t+zero_,t+zero_,V)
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
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
    U=[1 for i in 1:nvars]
    Values=Vector{Any}(undef,2*t-1)

    for i in 1:2*t-1
        U=U.*A
        Values[i]=blackbox(U)
    end
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=Nemo.matrix(Nemo.QQ,t,t,V)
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
            Vtemp=Nemo.matrix(Nemo.QQ,t+zero_,t+zero_,V)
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
        Vtemp=Nemo.matrix(Nemo.QQ,t,t,V)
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
                Vtemp=Nemo.matrix(Nemo.QQ,t+zero_,t+zero_,V)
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
    Vtemp=Nemo.matrix(Nemo.QQ,t,t+1,V)
    l=Nemo.nullspace(Vtemp)[2]
    G,p=Nemo.polynomial_ring(Nemo.QQ,:p)
    L=sum([l[i]*p^(i-1) for i in 1:t+1])
    mis=Nemo.roots(L)
    Exp=[Primes.factor(BigInt(numerator(i))) for i in mis]
    ExpD=[Primes.factor(BigInt(denominator(i))) for i in mis]
    Exponents=[ (Nemo.is_empty(Exp[i][A[j]]) ? 0 : Exp[i][A[j]] ) - (Nemo.is_empty(ExpD[i]) ? 0 : ExpD[i][A[j]] ) for i in 1:t, j in 1:nvars ]
    return Exponents, is_poly, mis
end

function generating_coefficients(mis,Values)
    t=length(mis)
    M=[mis[j]^i for i in 1:t, j in 1:t]
    Helper=hcat(M,-Values[1:t])
    M=Nemo.matrix(Nemo.QQ,t,t+1,Helper)
    ais=Nemo.nullspace(M)[2]
    return ais[1:t,1]
end

# from packages/Algebra/Polynomials/sparse_determinants.jl (benortiwari; GFPolyhedraArithmetic,
# Code/MatrixBOT.jl, Betsani and Zafeirakis Zafeirakopoulos), moved here in the reorganization by
# concept: Ben-Or–Tiwari of a black box `[f, data]` with a known number of terms, nothing about
# determinants
"""
    benortiwari(blackbox, vars, t = 1)

Ben-Or–Tiwari with a known number `t` of monomials, over the integers: `blackbox = [f, data]`
is evaluated as `f(data, vars, point)` at the powers `p^0, …, p^(2t-1)` of the first primes;
returns the polynomial in `vars`. From GFPolyhedraArithmetic, Code/MatrixBOT.jl (fixed in
consolidation step 4, see the header of this file).
"""
function benortiwari(blackbox, vars, t=1)

    nvars =length(vars)
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
    U=[A[j]^i for i in 0:2*t-1, j in 1:nvars]

    # constant_coefficient should be cast to BigInt
    Values=[ blackbox[1](blackbox[2],vars,U[i,:]) for i in 1:2*t]

    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=Nemo.matrix(Nemo.ZZ,t,t,V)
    t=Nemo.rank(Vtemp)
    V=V[1:t,1:t]
    S=[Values[t+i] for i in 1:t]
    V=hcat(V,S)
    V=Nemo.matrix(Nemo.ZZ,t,t+1,V)
    l=Nemo.nullspace(V)[2]

    G, p = Nemo.polynomial_ring(Nemo.ZZ, :p) #in honour of panagiotiani

    L=sum([ l[i]*p^(i-1) for i in 1:t+1])
    mis=Nemo.roots(L)
    Exp=[Primes.factor(BigInt(i)) for i in mis]
    M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
    values=-Values[1:t]
    Helper=hcat(M,values)
    M=Nemo.matrix(Nemo.QQ,t,t+1,Helper)
    ais=Nemo.nullspace(M)[2]
    # consolidation step 4: normalize the null vector so that its last entry is 1
    ais=[ais[i, 1] // ais[t+1, 1] for i in 1:t+1]

    return sum( [ BigInt(numerator(ais[i]))* prod([ vars[j]^Exp[i][A[j]] for j in 1:nvars ]) for i in 1:t])

end

###Find k:=exact number of monomials AND Λ:=minimal polynomial with BERLEKAMP-MASSEY
###LIST VERSION
#Saves points U
function number_of_monomials_bm_list(blackbox,nvars,zero_=1)
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
    U=[A[j] for j in 1:nvars]
    #println("The points of interpolation are: ",U)
    Values=[blackbox(U)]
    U=permutedims(U)
    #println("The Values are: ",Values)
    L = Nemo.QQ.([1])
    B= Nemo.QQ.([])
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
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
    U=A
    Values=[blackbox(U)]
    #println("The Values are: ",Values)
    L = Nemo.QQ.([1])
    B= Nemo.QQ.([])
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
    R,x = Nemo.polynomial_ring(Nemo.QQ,"x")
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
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
        coeff=Nemo.coefficients(L)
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
    R,x = Nemo.polynomial_ring(Nemo.QQ,"x")
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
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
        coeff=Nemo.coefficients(L)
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
#     R,x = Nemo.polynomial_ring(Nemo.QQ,"x")
#     A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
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
#         coeff=Nemo.coefficients(L)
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
#     L=L/Nemo.coefficients(L)[0]
#     t=length(L)-1
#     return t,reverse(L),Values[1:2*t]
# end
#Does not save points U
# function number_of_monomials_bm_pol4(blackbox,nvars,zero_=1)
#     R,x = Nemo.polynomial_ring(Nemo.QQ,"x")
#     A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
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
#         coeff=Nemo.coefficients(L)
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
#     L=L/Nemo.coefficients(L)[0]
#     t=length(L)-1
#     return t,reverse(L),Values[1:2*t]
# end
###POLYNOMIAL VERSION BREAK UP D_cur//D
#Saves points U
function number_of_monomials_bm_pol3(blackbox,nvars,zero_=1)
    R,x = Nemo.polynomial_ring(Nemo.QQ,"x")
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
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
        coeff=Nemo.coefficients(L)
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
    L=L/Nemo.coefficients(L)[0]
    t=length(L)-1
    return t,reverse(L),Values[1:2*t]
end
#Does not save points U
function number_of_monomials_bm_pol4(blackbox,nvars,zero_=1)
    R,x = Nemo.polynomial_ring(Nemo.QQ,"x")
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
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
        coeff=Nemo.coefficients(L)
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
    L=L/Nemo.coefficients(L)[0]
    t=length(L)-1
    return t,reverse(L),Values[1:2*t]
end


# =============================================================================================
# alcyon API (consolidation step 4), built on the functions above
# =============================================================================================

"""
    interpolation_points(n) -> Vector{BigInt}

The base point `(p_1, …, p_n)` of the sparse interpolation: the first `n` primes. The black
box is evaluated at its powers `(p_1^i, …, p_n^i)`, `i = 1, 2, …`.
"""
interpolation_points(n::Integer) = [BigInt(Primes.nextprime(1, i)) for i in 1:n]

using ...Citation: cite      # the papers implemented here, cited inside the functions

"""
    berlekamp_massey(s) -> (L, Λ)

The Berlekamp–Massey algorithm over a field (exact: integers are converted to
`Rational{BigInt}`): the shortest linear recurrence `s[k] + Λ[2] s[k-1] + … + Λ[L+1] s[k-L] = 0`
(`k > L`) generating the sequence `s`; `Λ = [1, Λ[2], …, Λ[L+1]]` are the coefficients of the
connection polynomial `1 + Λ_1 z + … + Λ_L z^L`. If `s_k = Σ_{j=1}^t c_j m_j^k` with distinct
`m_j` and `length(s) ≥ 2t`, then `L = t` and the `m_j` are the roots of
`z^L + Λ_1 z^{L-1} + … + Λ_L` (`reverse(Λ)`, see [`minimal_polynomial`](@ref)).

The textbook algorithm ([DBLP:journals/tit/Massey69](@cite)); GFPolyhedraArithmetic's
black-box variants (with early termination) are `number_of_monomials_bm_list` …
`number_of_monomials_bm_pol4`.
"""
function berlekamp_massey(s::AbstractVector)
    cite("DBLP:journals/tit/Massey69")   # the Berlekamp–Massey algorithm
    x = [s[i] isa Union{Integer,Rational} ? Rational{BigInt}(s[i]) : s[i] for i in eachindex(s)]
    isempty(x) && return 0, [1]
    o = one(x[1])
    C = [o]; B = [o]
    L = 0; m = 1; b = o
    for n in 1:length(x)
        d = x[n]
        for i in 1:L
            d += C[i+1] * x[n-i]
        end
        if iszero(d)
            m += 1
        elseif 2L <= n - 1
            T = copy(C)
            coef = d / b
            C = vcat(C, fill(zero(o), max(0, length(B) + m - length(C))))
            for i in eachindex(B)
                C[i+m] -= coef * B[i]
            end
            L = n - L; B = T; b = d; m = 1
        else
            coef = d / b
            C = vcat(C, fill(zero(o), max(0, length(B) + m - length(C))))
            for i in eachindex(B)
                C[i+m] -= coef * B[i]
            end
            m += 1
        end
    end
    return L, C[1:L+1]
end

"""
    minimal_polynomial(s) -> Vector

The coefficients `[1, Λ_1, …, Λ_L]` of the minimal polynomial `z^L + Λ_1 z^{L-1} + … + Λ_L`
of the linearly recurrent sequence `s` (highest degree first), by [`berlekamp_massey`](@ref).
"""
minimal_polynomial(s::AbstractVector) = berlekamp_massey(s)[2]

_nemo_QQ(x::Union{Integer,Rational}) = Nemo.QQ(x)
_nemo_QQ(x) = x
"""
    ben_or_tiwari(blackbox, n; zero_ = 4, method = :bm) -> Dict{Vector{Int}, Rational{BigInt}}

Sparse interpolation of a Laurent polynomial in `n` variables given by a black box
`blackbox(pt)` (exact values; `pt` a vector of `BigInt`s): the exponent vectors of its
monomials and their coefficients. The number of monomials is found with `zero_` consecutive
zero discrepancies of Berlekamp–Massey (`method = :bm`, `number_of_monomials_bm_list`) or zero
Hankel determinants (`method = :det`, `number_of_monomials_det`); then the monomials are the
roots of the minimal polynomial, factored over the primes of [`interpolation_points`](@ref)
(`generating_monomials`), and the coefficients solve a transposed Vandermonde system
(`generating_coefficients`). Ben-Or and Tiwari [DBLP:conf/stoc/Ben-OrT88](@cite), with
Berlekamp–Massey [DBLP:journals/tit/Massey69](@cite); the algorithms of GFPolyhedraArithmetic
(Betsani, Zafeirakis Zafeirakopoulos).
"""
function ben_or_tiwari(blackbox, n::Integer; zero_::Integer = 4, method::Symbol = :bm)
    cite("DBLP:conf/stoc/Ben-OrT88"); cite("DBLP:journals/tit/Massey69")
    blackbox_q = pt -> _nemo_QQ(blackbox(pt))    # exact values in Nemo's QQ
    t, vals = if method === :bm
        r = number_of_monomials_bm_list(blackbox_q, n, zero_)
        r[1], r[3]
    elseif method === :det
        r = number_of_monomials_det(blackbox_q, n, 2, zero_)
        r[1], r[2]
    else
        throw(ArgumentError("method must be :bm or :det"))
    end
    result = Dict{Vector{Int},Rational{BigInt}}()
    t == 0 && return result
    A = interpolation_points(n)
    exps, _, mis = generating_monomials(vals, _ -> 1, A)
    coeffs = generating_coefficients(mis, vals)
    for i in 1:t
        c = Rational{BigInt}(coeffs[i])
        iszero(c) || (result[Vector{Int}(exps[i, :])] = c)
    end
    return result
end

"""
    sparse_interpolation(blackbox, vars::Vector{Symbol}; zero_ = 4, method = :bm) -> MPoly
    sparse_interpolation(p::MultivariatePolynomial; kw...)

The polynomial (over QQ, in the variables `vars`) computed by [`ben_or_tiwari`](@ref) from the
black box `blackbox(pt)`, `pt` a vector of values of `vars` (an error if the result has
negative exponents; use `ben_or_tiwari` for Laurent polynomials). The second form interpolates
the black box `pt -> p(pt)` (a check of the algorithm).
"""
function sparse_interpolation(blackbox, vars::AbstractVector{Symbol}; kw...)
    cite("DBLP:conf/stoc/Ben-OrT88")
    terms = ben_or_tiwari(blackbox, length(vars); kw...)
    any(e -> any(<(0), e), keys(terms)) &&
        throw(ArgumentError("the black box is a Laurent polynomial (negative exponents); use ben_or_tiwari"))
    xs = [polyvar(v) for v in vars]
    r = zero(MPoly)
    for (e, c) in terms
        m = one(MPoly)
        for j in eachindex(e)
            e[j] > 0 && (m *= xs[j]^e[j])
        end
        r += c * m
    end
    return r
end
function sparse_interpolation(p::MultivariatePolynomial; kw...)
    vs = vars(p)
    bb(pt) = evaluate(p, (vs[j] => QQRat(pt[j]) for j in eachindex(vs))...)
    return sparse_interpolation(bb, vs; kw...)
end
