# Determinants of polynomial matrices by sparse interpolation (Ben-Or–Tiwari): the determinant
# is a black box (evaluate the entries, take the determinant over QQ), interpolated with the
# Hankel-rank monomial count of sparse_interpolation.jl.
#
# Part of alcyon.Algebra.Polynomials (module file packages/Algebra/Polynomials/Polynomials.jl).
# Authors and origin:
#  - Betsani (git name; the email suggests Eugenia Betsani) and Zafeirakis Zafeirakopoulos,
#    GFPolyhedraArithmetic (https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic),
#    Code/MatrixBOT.jl ("BEN-OR TIWARI FOR DETERMINANT OF POLYNOMIAL MATRICES"; this file is
#    that one, moved with git mv in consolidation step 4). It was loaded as the submodule
#    alcyon.Geometry.GFPolyhedraArithmetic.MatrixBOT, because it redefined
#    number_of_monomials_rank, generating_monomials and generating_coefficients of
#    Code/Functions.jl with other meanings.
#  - Consolidation step 4 (2026): the redefined functions are renamed
#    (_matrix_number_of_monomials_rank, _matrix_generating_monomials; generating_coefficients
#    was identical to the one of sparse_interpolation.jl and is not repeated); the debugging
#    output is removed; `sparse_determinant` is new. Bugs fixed (they were recorded as
#    @test_broken):
#      * SymDet built `matrix(Nemo.QQ, m, m, Mat)` from a matrix of polynomials (which cannot
#        be converted to QQ) before evaluating it: the entries are now evaluated first (and a
#        vector of rows, as in Code/G4.jl, is accepted);
#      * generating_monomials used `nvars` before defining it: the number of variables is
#        passed;
#      * benortiwari used `AbstractAlgebra.ZZ` without importing AbstractAlgebra, read the
#        prime factorizations at the index j instead of the prime A[j], and assumed that the
#        null vector of the coefficient system ends with 1 (it is now normalized).

# --- black box: the determinant at a point ----------------------------------------------------

_eval_entry(a::Number, vals) = a
_eval_entry(a, vals) = Nemo.evaluate(a, vals)
_as_matrix(M::AbstractMatrix) = M
_as_matrix(M::AbstractVector{<:AbstractVector}) = permutedims(reduce(hcat, M))

"""
    SymDet(M, vars, vals)

The determinant (over QQ) of the polynomial matrix `M` (Nemo/AbstractAlgebra polynomials and
numbers; a matrix or a vector of rows) at the point `vars = vals`.
From GFPolyhedraArithmetic, Code/MatrixBOT.jl (fixed in consolidation step 4: the entries are
evaluated before the matrix is built).
"""
function SymDet(Mat, vars, vals)
    E = _as_matrix(Mat)
    m = size(E, 1)
    V = Nemo.matrix(Nemo.QQ, m, m, [Nemo.QQ(_eval_entry(E[i, j], vals)) for i in 1:m, j in 1:m])
    ###PROBLEM FOR LAURENT SEE FURTHER
    return Nemo.det(V)
end

"""
    find_det(G, R, t = 1, zero_ = 4) -> ((exponents, mis), coefficients)

The determinant of the polynomial matrix `G` (entries in the Nemo polynomial ring `R`) by
sparse interpolation: the exponent matrix (one row per monomial), the roots `mis` and the
coefficients. From GFPolyhedraArithmetic, Code/MatrixBOT.jl.
"""
function find_det(G, R, t = 1, zero_ = 4)
    # extra= alexprocess(G,gens(R))
    # G = [[ e*extra for e in r] for r in G]
    vars = Nemo.gens(R)
    bt = _matrix_number_of_monomials_rank([SymDet, G], vars, t, zero_)
    #bt=t, Values[1:2*t], V[1:t,1:t]
    mon = _matrix_generating_monomials(bt[2], length(vars))
    #mon=Exponents, mis
    coeff = generating_coefficients(mon[2], bt[2])
    # return bt/extra^length(G)
    return mon, coeff
end

"""
    sparse_determinant(G, R; zero_ = 4)

The determinant of the polynomial matrix `G` (entries in the Nemo polynomial ring `R`, or
numbers) as an element of `R`, by sparse interpolation ([`find_det`](@ref)).
(consolidation step 4)
"""
function sparse_determinant(G, R; zero_::Integer = 4)
    (exps, _), coeffs = find_det(G, R, 1, zero_)
    xs = Nemo.gens(R)
    r = zero(R)
    for i in eachindex(coeffs)
        r += Nemo.base_ring(R)(coeffs[i]) * prod(xs[j]^exps[i, j] for j in eachindex(xs); init = one(R))
    end
    return r
end

# The Hankel-rank monomial count of sparse_interpolation.jl (number_of_monomials_rank) for a
# black box `blackbox = [f, data]` evaluated as f(data, vars, point), starting at the powers
# p^1. From GFPolyhedraArithmetic, Code/MatrixBOT.jl (number_of_monomials_rank).
function _matrix_number_of_monomials_rank(blackbox,vars,t=50,zero_=1)
    nvars=length(vars)
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
    U=[A[j]^i for i in 1:2*t-1,j in 1:nvars]
    Values=[ blackbox[1](blackbox[2],vars,U[i,:]) for i in 1:2*t-1]
    V=[Values[i+j-1] for i in 1:t,j in 1:t]
    Vtemp=Nemo.matrix(Nemo.QQ,t,t,V)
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
        U=vcat(U,[A[j]^i for i in t:2*t-1, j in 1:nvars])
        Values=vcat(Values,[ blackbox[1](blackbox[2],vars,U[i,:]) for i in t:2*t-1])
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
                Values=vcat(Values,[ blackbox[1](blackbox[2],vars,U[i,:]) for i in 2*t_max:2*(t+zero_)-1])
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
        Values=vcat(Values,[ blackbox[1](blackbox[2],vars,[A[j]^(2*t) for j in 1:nvars])])
    end

    return t, Values[1:2*t], V[1:t,1:t]
end

# From GFPolyhedraArithmetic, Code/MatrixBOT.jl (generating_monomials); consolidation step 4:
# the number of variables is an argument (it was used before its definition).
function _matrix_generating_monomials(Values, nvars)
    A=[BigInt(Primes.nextprime(1,i)) for i in 1:nvars]
    t=floor(Int,length(Values)/2)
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
    Exponents=[ Exp[i][A[j]] - ExpD[i][A[j]] for i in 1:t, j in 1:nvars ]
    return Exponents, mis
end

"""
    alexprocess(A, vars)

The monomial `1 / x^e` that clears the negative exponents of the entries of the matrix `A`
(vector of rows). From GFPolyhedraArithmetic, Code/MatrixBOT.jl (unused by find_det).
"""
function alexprocess(A,vars)
    n=length(vars)
    Helper=[A[i][j] for i in 1:length(A), j in 1:length(A[1])]
    extra=[0 for i in 1:n]
    for el in Helper
        if typeof(el)!= Int64
            Exp=[exp for exp in Nemo.exponent_vectors(el)]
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

"""
    benortiwari(blackbox, vars, t = 1)

Ben-Or–Tiwari with a known number `t` of monomials, over the integers: `blackbox = [f, data]`
is evaluated as `f(data, vars, point)` at the powers `p^0, …, p^(2t-1)` of the first primes;
returns the polynomial in `vars`. From GFPolyhedraArithmetic, Code/MatrixBOT.jl (fixed in
consolidation step 4, see the header).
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
