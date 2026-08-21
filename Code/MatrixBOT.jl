#BEN-OR TIWARI FOR DETERMINANT OF POLYNOMIAL MATRICES

using Primes
using Nemo

#MATRICES IMPLEMENTATION

# map(a -> evaluate(a,[x,y,z],[1,1,1]),G)

function SymDet(Mat,vars,vals)
    #Make Abstract Algebra Matrix
    m=size(Mat)[1]
    Mat=matrix(Nemo.QQ,m,m,Mat)
    #Substitute values into Matrix and find Determinant
    ###PROBLEM FOR LAURENT SEE FURTHER
    tmp=Nemo.det(map(a-> evaluate(a,vars, vals), Mat))
    # println(tmp)
    return tmp
end

function find_det(G,R,t=1,zero_=4)
    # extra= alexprocess(G,gens(R))
    # G = [[ e*extra for e in r] for r in G]
    bt=number_of_monomials_rank([SymDet,G], gens(R),t,zero_)
    #bt=t, Values[1:2*t], V[1:t,1:t]
    mon=generating_monomials(bt[2])
    #mon=Exponents, mis
    coeff=generating_coefficients(mon[2],bt[2])
    # return bt/extra^length(G)
    return mon,coeff
end

function number_of_monomials_rank(blackbox,vars,t=50,zero_=1)
    nvars=length(vars)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[A[j]^i for i in 1:2*t-1,j in 1:nvars]
    println("The points of interpolation are: ",U)
    Values=[ blackbox[1](blackbox[2],vars,U[i,:]) for i in 1:2*t-1]
    println(Values)
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(Nemo.QQ,t,t,V)
    counter=0
    t_max=t #max size of matrix, 2*t_max max size of values
    t=Nemo.rank(Vtemp)

    if t<t_max
        counter=1
        
        if t_max < t+zero_
            U=vcat(U,[A[j]^i for i in 2*t_max:2*(t+zero_)-1, j in 1:nvars])
            Values=vcat(Values,[ blackbox[1](blackbox[2],vars,U[i,:]) for i in 2*t_max:2*(t+zero_)-1])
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
        Values=vcat(Values,[ blackbox[1](blackbox[2],vars,U[i,:]) for i in t:2*t-1])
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
                Values=vcat(Values,[ blackbox[1](blackbox[2],vars,U[i,:]) for i in 2*t_max:2*(t+zero_)-1])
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
        Values=vcat(Values,[ blackbox[1](blackbox[2],vars,[A[j]^(2*t) for j in 1:nvars])])   
    end

    return t, Values[1:2*t], V[1:t,1:t]
end 

function generating_monomials(Values)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    nvars=length(A)
    t=floor(Int,length(Values)/2)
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
    return Exponents, mis
end

function generating_coefficients(mis,Values)
    t=length(mis)
    M=[mis[j]^i for i in 1:t, j in 1:t]
    Helper=hcat(M,-Values[1:t])
    M=matrix(Nemo.QQ,t,t+1,Helper)
    ais=nullspace(M)[2]
    return ais[1:t,1]
end

function alexprocess(A,vars)
    n=length(vars)
    Helper=[A[i][j] for i in 1:length(A), j in 1:length(A[1])]
    extra=[0 for i in 1:n]
    for el in Helper
        if typeof(el)!= Int64
            Exp=[exp for exp in exponent_vectors(el)]
            for i in 1:length(Exp)
                for j in 1:n
                    if Exp[i][j]<extra[j]
                        extra[j]=Exp[i][j]
                    end
                end
            end
        end
    end
    return 1/prod([ vars[i]^extra[i] for i in 1:n])
end

function benortiwari(blackbox, vars, t=1)

    nvars =length(vars)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[A[j]^i for i in 0:2*t-1, j in 1:nvars]

    # constant_coefficient should be cast to BigInt
    Values=[ blackbox[1](blackbox[2],vars,U[i,:]) for i in 1:2*t]

    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=matrix(AbstractAlgebra.ZZ,t,t,V)
    t=rank(Vtemp)
    V=V[1:t,1:t]
    S=[Values[t+i] for i in 1:t]
    V=hcat(V,S)
    V=matrix(AbstractAlgebra.ZZ,t,t+1,V)
    l=nullspace(V)[2]

    G, p = polynomial_ring(Nemo.ZZ, :p) #in honour of panagiotiani

    L=sum([ l[i]*p^(i-1) for i in 1:t+1])
    mis=roots(L)
    println(mis)
    Exp=[Primes.factor(BigInt(i)) for i in mis]
    M=[mis[j]^(i-1) for i in 1:t, j in 1:t]
    values=-Values[1:t]
    Helper=hcat(M,values)
    M=matrix(Nemo.ZZ,t,t+1,Helper)
    ais=nullspace(M)[2]
    
    return sum( [ Int(ais[i])* prod([ vars[j]^Exp[i][j] for j in 1:nvars ]) for i in 1:t])

end
