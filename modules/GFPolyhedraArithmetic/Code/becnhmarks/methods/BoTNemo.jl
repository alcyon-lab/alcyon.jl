using Nemo
using Primes

struct RatTerm
    num::Vector{Tuple{Int,Vector{Int}}}   # numerator monomials: (coefficient, exponent vector)
    den::Vector{Vector{Int}}              # denominator factors (1 - x^ray), ray exponent vectors
end

struct RatFunction
    nvars::Int
    terms::Vector{RatTerm}
end

# Split `s` on single-char `sep`, only where parenthesis depth is 0.
function split_depth0(s::AbstractString, sep::Char)
    parts = String[]
    depth = 0
    buf = IOBuffer()
    for c in s
        if c == '('
            depth += 1
            write(buf, c)
        elseif c == ')'
            depth -= 1
            write(buf, c)
        elseif c == sep && depth == 0
            push!(parts, String(take!(buf)))
        else
            write(buf, c)
        end
    end
    push!(parts, String(take!(buf)))
    return parts
end

function strip_outer_parens(s::AbstractString)
    if !(startswith(s, "(") && endswith(s, ")"))
        return s
    end
    depth = 0
    for (i, c) in enumerate(s)
        depth += c == '(' ? 1 : c == ')' ? -1 : 0
        if depth == 0
            return i == lastindex(s) ? s[2:end-1] : s
        end
    end
    return s
end

const ATOM_RE = r"^x\[(\d+)\](?:\^\(?(-?\d+)\)?)?$"
const COEF_RE = r"^\(?(-?\d+)\)?$"

function parse_monomial(s::AbstractString, nvars::Int)
    e = zeros(Int, nvars)
    coef = 1
    s == "1" && return (coef, e)
    for atom in split(s, "*")
        m = match(ATOM_RE, atom)
        if m !== nothing
            idx = parse(Int, m.captures[1])
            ex = m.captures[2] === nothing ? 1 : parse(Int, m.captures[2])
            e[idx+1] += ex
            continue
        end
        cm = match(COEF_RE, atom)
        cm === nothing && error("could not parse monomial atom: $atom (in $s)")
        coef *= parse(Int, cm.captures[1])
    end
    return (coef, e)
end

function parse_rat(path::AbstractString)
    content = replace(read(path, String), r"\s+" => "")
    nvars = 0
    for m in eachmatch(r"x\[(\d+)\]", content)
        nvars = max(nvars, parse(Int, m.captures[1]) + 1)
    end
    terms = RatTerm[]
    for t in split_depth0(content, '+')
        parts = split_depth0(t, '/')
        length(parts) == 2 || error("expected NUM/DEN term, got: $t")
        numstr, denstr = parts
        numstr = strip_outer_parens(numstr)
        nummonos = numstr == "1" ? [(1, zeros(Int, nvars))] :
                   [parse_monomial(m, nvars) for m in split_depth0(numstr, '+')]
        denstr = strip_outer_parens(denstr)
        denrays = Vector{Int}[]
        for f in split_depth0(denstr, '*')
            f2 = strip_outer_parens(f)
            startswith(f2, "1-") || error("expected denominator factor (1-...), got: $f2")
            coef, exps = parse_monomial(f2[3:end], nvars)
            coef == 1 || error("unexpected coefficient $coef in denominator factor: $f2")
            push!(denrays, exps)
        end
        push!(terms, RatTerm(nummonos, denrays))
    end
    return RatFunction(nvars, terms)
end

function monomial_str(c::Int, e::Vector{Int})
    atoms = String[]
    for j in eachindex(e)
        e[j] == 0 && continue
        push!(atoms, e[j] == 1 ? "x[$(j-1)]" : "x[$(j-1)]^($(e[j]))")
    end
    sign = c < 0 ? "-" : ""
    ac = abs(c)
    isempty(atoms) && return sign * string(ac)
    coef = ac == 1 ? "" : "$ac*"
    return sign * coef * join(atoms, "*")
end

function join_signed(strs::AbstractVector{<:AbstractString})
    isempty(strs) && return "0"
    out = strs[1]
    for s in strs[2:end]
        out *= startswith(s, "-") ? " - " * s[2:end] : " + " * s
    end
    return out
end

function Base.show(io::IO, term::RatTerm)
    numstr = join_signed([monomial_str(c, e) for (c, e) in term.num])
    denstr = join(["(1-" * monomial_str(1, b) * ")" for b in term.den], "*")
    print(io, isempty(term.den) ? numstr : "($numstr)/($denstr)")
end

function Base.show(io::IO, rf::RatFunction)
    print(io, join(sprint.(show, rf.terms), " + "))
end

function native_simplify_count(rf::RatFunction)
    K, xs = laurent_polynomial_ring(Nemo.QQ, ["x$(i)" for i in 0:rf.nvars-1])
    total = zero(K)
    for term in rf.terms
        numval = sum(c*prod(xs[j]^e[j] for j in 1:rf.nvars) for (c,e) in term.num)
        denval = prod(1 - prod(xs[j]^e[j] for j in 1:rf.nvars) for e in term.den)
        total += numval // denval
    end
    return length(numerator(total))
end

function evaluate_rat(rf::RatFunction, pt::AbstractVector)
    total = zero(pt[1])
    for term in rf.terms
        numval = sum(c * prod(pt[j]^e[j] for j in 1:rf.nvars) for (c, e) in term.num)
        denval = prod(1 - prod(pt[j]^e[j] for j in 1:rf.nvars) for e in term.den)
        total += numval // denval
    end
    return total
end

function load_rat_blackbox(path::AbstractString)
    rf = parse_rat(path)
    honest(pt) = evaluate_rat(rf, pt)
    return (; honest, nvars=rf.nvars)
end

function evaluate_mod(rf::RatFunction, b::AbstractVector{<:Integer}, p::Integer, m::Integer)

    M=GF(m)
    P=M(0)

    for t in rf.terms
        # println(nums,dens)
        num_=M(0)
        for (c, e) in t.num
            monomial=M(1)
            for j in 1:rf.nvars
                monomial*=M(b[j])^(mod(p * e[j], m-1 ))
            end
            num_+=M(c)*monomial
        end
        den_=M(1)
        if num_ != 0
            for e in t.den
                monomial=M(1)
                for j in 1:rf.nvars
                    monomial*=M(b[j])^(mod(p * e[j], m-1 ))
                end
                if monomial==M(1)
                    println(t)
                    println("Unable to compute v$p")
                    throw(ArgumentError("evaluate_mod: unlucky prime m=$m, denominator's monomial $monomial is equal to 1 mod $m"))
                end
                den_=den_*(M(1)-monomial)
            end
        end
        P+=num_*inv(den_)
    end
    return P
end

function estimate_max_value(rf::RatFunction, primes::AbstractVector{<:Integer}, k::Integer)
    monomial_weight(e::Vector{Int}) = prod(Rational{BigInt}(primes[j])^e[j] for j in 1:rf.nvars)

    best_rho = zero(Rational{BigInt})
    best_c = 0
    for term in rf.terms
        den_rho = one(Rational{BigInt})
        for b in term.den
            den_rho *= max(one(Rational{BigInt}), monomial_weight(b))
        end
        for (c, e) in term.num
            rho = monomial_weight(e) / den_rho
            if rho > best_rho
                best_rho = rho
                best_c = c
            end
        end
    end
    return abs(best_c) * best_rho^k
end

function mod_zero_det(blackbox::RatFunction, A::AbstractVector{<:Integer}, t::Integer, candidates::AbstractVector{<:Integer} )
    max_value= 2*estimate_max_value(blackbox, A, 2 * t - 1)
    # println(max_value)
        
    mods = []
    dets = []
    prod_mods = BigInt(1) 
    
    # This is a dictionary to store the matrices as they are computed. 
    VD = Dict{}()

    c=1
    # TODO Think how to choose primes so that we need less. E.g. take one prime close to sqrt(max_value)

    while prod_mods <= max_value

        m = candidates[c]
        c+=1 
            # Values = [blackbox([ A[j]^i for j in 1:length(A)]) for i in 1:2*t-1]
        local mValues
        try
            mValues = [evaluate_mod(blackbox, A, i, m) for i in 1:2*t-1]
        catch err
            err isa ArgumentError || rethrow()
            println("modulus: ", m, " is unlucky, skipping: ", err.msg)
            continue
        end

        M = matrix(GF(m),t,t,[ mValues[i+j-1] for i in 1:t, j in 1:t])
        # print(typeof(M))
        # println(M)
        push!(dets, Nemo.det(M))
        push!(mods, m)
        VD[m] = mValues
        prod_mods *= m
        if dets[end] != GF(m)(0)
            return [], false
        end

        # println("modulus: ", m, " has determinant : ", dets[end])

    end
    # println("moduli", mods)
    # println("determinants: ", dets)
    return VD, all(iszero,dets)
end

function mod_zero_det(VD::Dict{Any, Any},  t::Integer)
    dets = []        
                
    for (m,mValues) in VD

        M = matrix(GF(m),t,t,[ mValues[i+j-1] for i in 1:t, j in 1:t])
        # TODO Get the matrix function and type as arguments instead of hardcoding nemo
        # TODO do not reconstruct the whole matrix every time
        push!(dets, Nemo.det(M))

        if dets[end] != GF(m)(0)
            return false
        end

    end
        
    return  all(iszero,dets)
end

### Functions for binary search
function binary_search_for_full_rank_via_dets(blackbox::RatFunction, nvars)

 
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
        
    high_primes = reverse(Primes.primes(2^60,2^60+2^20))
    low_primes = Primes.primes(2^30, 2^30+2^20)
    # low_primes = Primes.primes(2^10, 2^11)
 
    candidates = [ BigInt(i) for i in collect(Iterators.Flatten(collect(zip(high_primes,low_primes))))]
    # candidates = high_primes
    # println("The candidates are ", candidates)
    # This is a dictionary to strore the matrices as they are computed. 
    mVls = Dict{}()
        
    # Here we double and construct the matrix to find zero determinant
    t=2 
    while true
        mVls, zero_det = mod_zero_det(blackbox, A, t, candidates)
        if zero_det
            break
        end
        # We doubled everything
        println("t is ", t, " and the determinant is non zero")
        t*=2
        println("t is now", t)
    end

    u = t  
    l = t//2

    # Now we have matrix large enough to have a zero determinant, we can use that one. 

    println("We start the binary search")

    while u-l>1
        m=Int(l+floor(Int,(u-l)/2))
        println(" m is ", m, "l is ", l, " u is ", u)
        if mod_zero_det(mVls, m) 
            u=m
        else
            l=m
        end
    end
    println("The rank is ", l)
    return l
end

###DIFFERENT APPROACH

function number_of_monomials_for_polynomial(box,nvars,t=50)
    A=[BigInt(2) for i in 1:nvars]
    p=nextprime(t+3)
    U=[A[i]^(p-1) for i in 1:nvars]
    println("hi1")
    println("prime: ",p)
    value=evaluate_rat(box,Nemo.QQ.(U))
    v_mod=Int(lift(Nemo.ZZ,GF(p)(value)))
    println("number of value: ",p-1)
    println("value: ",value)
    println("modular value: ",v_mod)
    t=2*max(v_mod,t)
    while true
        # println("hi2")
        p=nextprime(t+1)
        U=[A[i]^(p-1) for i in 1:nvars]
        value=evaluate_rat(box,Nemo.QQ.(U))
        temp=Int(lift(Nemo.ZZ,GF(p)(value)))
        if v_mod==temp
            t=temp
            break
        end
        v_mod=temp
        println("number of value: ",p-1)
        println("value: ",value)
        println("modular value: ",v_mod)
        t=2*max(v_mod,t)
    end
    return t
end

function min_pol_hankel(box,nvars,k)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[1 for i in 1:nvars]
    Values=Vector{Any}(undef,2*k)
    for i in 1:2*k
        U=U.*A
        Values[i]=evaluate_rat(box,Nemo.QQ.(U))
    end
    V=hcat([Values[i+j-1] for i in 1:k,j in 1:k],[Values[k+i] for i in 1:k])
    Vtemp=matrix(Nemo.QQ,k,k+1,V)
    l=Nemo.nullspace(Vtemp)[2]
    G,p=polynomial_ring(Nemo.QQ,:p)
    L=sum([l[i]*p^(i-1) for i in 1:k+1])
    return L
end

function min_pol_bm_list(box,nvars,k)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[1 for i in 1:nvars]
    Values=Vector{Any}(undef,2*k)
    for i in 1:2*k
        U=U.*A
        Values[i]=evaluate_rat(box,Nemo.QQ.(U))
    end
    L = QQ.([1])
    B= QQ.([])
    deg_=0
    D=1
    for step in 1:2*k 
        println("WE ARE AT STEP ",step)
        D_cur=Values[step]
        if step>1 && deg_>0
            D_cur+=sum(L[end-i]*Values[step-i] for i in 1:deg_)
        end
        #println("The current discrepancy is: ",D_cur)
        if D_cur==0
            #println("The updated L is: ",L)
            B=vcat(B,0)
            #println("The updated B is: ",B)
            #println("The degree stays the same")
        elseif D_cur!=0 && 2*deg_<step
            #println("Case 2deg<r")
            deg_=step-deg_
            B_shifted = vcat(B,0)
            B=L
            #println("The updated B is: ",B_)
            L=vcat(fill(0,deg_+1-length(L)),L)-((D_cur//D).*vcat(fill(0,deg_+1-length(B_shifted)),B_shifted))
            #println("The updated degree is: ",deg_)
            D=D_cur
        elseif D_cur!=0 && 2*deg_>=step
            #println("Case 2deg>=r")
            B=vcat(B,0)
            L=L-((D_cur//D).*vcat(fill(0,deg_+1-length(B)),B))
            #println("The updated L is: ",L)
            #println("The updated B is: ",B)
            #println("The updated degree is: ",deg_)
        end
    end
    G,p=polynomial_ring(Nemo.QQ,:p)
    l=sum([L[i]*p^(i-1) for i in 1:k+1])
    return l
end

function min_pol_bm_pol(box,nvars,k)
    G,p = polynomial_ring(Nemo.QQ,"p") #in honour of panagiotiani
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[1 for i in 1:nvars]
    Values=Vector{Any}(undef,2*k)
    for i in 1:2*k
        U=U.*A
        Values[i]=evaluate_rat(box,Nemo.QQ.(U))
    end
    L = G(1)
    B= G(0)
    deg_=0
    D=1
    #println("enter loop")
    for step in 1:2*k
        println("WE ARE AT STEP ",step)
        coeff=coefficients(L)
        D_cur=sum(coeff[i]*Values[step-i] for i in 0:deg_)
        #println("The current discrepancy is: ",D_cur)
        if D_cur==0
            #println("The updated L is: ",L)
            B=p*B
            #println("The updated B is: ",B)
            #println("The degree stays the same")
        elseif D_cur!=0 && 2*deg_<step
            #println("Case 2deg<r")
            deg_=step-deg_
            B_shifted = p*B
            B=L
            #println("The updated B is: ",B_)
            L=L-(D_cur//D)*B_shifted
            #println("The updated degree is: ",deg_)
            D=D_cur
        elseif D_cur!=0 && 2*deg_>=step
            #println("Case 2deg>=r")
            B=p*B
            L=L-(D_cur//D)*B
            #println("The updated L is: ",L)
            #println("The updated B is: ",B)
            #println("The updated degree is: ",deg_)
        end
    end
    return reverse(L)
end

function min_pol_bm_exteucl(box,nvars,k)
    G,p = polynomial_ring(Nemo.QQ,"p")
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    U=[1 for i in 1:nvars]
    Values=Vector{Any}(undef,2*k)
    for i in 1:2*k
        U=U.*A
        Values[i]=evaluate_rat(box,Nemo.QQ.(U))
    end
    R_0=p^(2*k)
    R_1=sum(Values[2*k-i]p^i for i in 0:2*k-1)
    V_0=G(0)
    V_1=G(1)
    while k<=degree(R_1)
        Q,R=divrem(R_0,R_1)
        V=V_0-Q*V_1
        R_0=R_1
        R_1=R
        V_0=V_1
        V_1=V
        println("step: ",degree(V_1))
    end
    return V_1/leading_coefficients(V_1)
end

###MODULAR MINIMAL POLYNOMIAL
function chinese_remainder(mod_l,Primes_,max_,k,flag)
    L=Vector{Any}(undef,k+1)
    R=Vector{Any}(undef,k+1)
    # println("hi8")
    for i in 1:k+1
        # println("WHAT IS THE KEYYYY: ",i)
        # println(Primes_)
        # println(typeof(mod_l))
        # println(typeof(mod_l[Primes_[1]]))
        L[i]=crt([mod_l[p][i] for p in Primes_],Primes_,flag)
    end
    # println("hi9")
    if !flag
        for i in 1:k+1
            println("reconstruction step: ",i)
            # R[i]=reconstruct(L[i],Nemo.ZZ(max_))
            println(reconstruct(Nemo.ZZ(L[i]),Nemo.ZZ.(max_),Nemo.ZZ.(max_)))
        end
        println("hi10")
        return R
    end
    return L
end

function min_pol_mod_hankel(box,nvars,k,flag=true)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    p=nextprime(2*nextprime(k^4)+1)
    Primes_=[]
    prime_prod=1
    max_coeff=(evaluate_rat(box,Nemo.QQ.(A))+2-Nemo.QQ(2)^(k-1))^k
    mod_Values = Dict{}()
    while prime_prod<max_coeff
        try 
            mod_Values[p]=[evaluate_mod(box,A,i,p) for i in 1:2*k]
            push!(Primes_,p)
            prime_prod*=Primes_[end]
            p=nextprime(p+1)
        catch err err isa ArgumentError || rethrow()
            println("modulus: ", m, " is unlucky, skipping: ", err.msg)
            p=nextprime(2*p+1)
            continue
        end
    end
    # println("hi1")
    Primes_ZZ=Nemo.ZZ.(Primes_)
    # mod_Values = Dict(p => Vector{Any}(undef,2*k) for p in Primes_)
    mod_l= Dict(p => Any[] for p in Primes_ZZ)
    # println("hi2")
    for p in Primes_
        # println("hi3")
        V=hcat([mod_Values[p][i+j-1] for i in 1:k,j in 1:k],[mod_Values[p][k+i] for i in 1:k])
        # println("hi4")
        Vtemp=matrix(Nemo.GF(p),k,k+1,V)
        # println("hi5")
        Vtemp=Nemo.nullspace(Vtemp)[2]
        mod_l[p]=[lift(Nemo.ZZ,Vtemp[i]) for i in 1:k+1]
        # println("hi6")
    end
    # println("primes: ",Primes_)
    # println("mod_l: ",mod_l)
    # println("hi7")
    l=chinese_remainder(mod_l,Primes_ZZ,max_coeff,k,flag)
    G,p=polynomial_ring(Nemo.QQ,:p)
    return sum([l[i]*p^(i-1) for i in 1:k+1])
end

function min_pol_mod_bm_pol(box,nvars,k,flag=true)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    p=nextprime(2*nextprime(BigInt(k)^4)+1)
    prime_prod=1
    Primes_=[]
    max_coeff=(evaluate_rat(box,Nemo.QQ.(A))+2-Nemo.QQ(2)^(k-1))^k
    mod_Values = Dict{}()
    while prime_prod<max_coeff
        try 
            mod_Values[p]=[evaluate_mod(box,A,i,p) for i in 1:2*k]
            push!(Primes_,p)
            prime_prod*=Primes_[end]
            p=nextprime(p+1)
        catch err err isa ArgumentError || rethrow()
            println("modulus: ", m, " is unlucky, skipping: ", err.msg)
            p=nextprime(2*p+1)
            continue
        end
    end
    # while prime_prod<max_coeff
    #     push!(Primes_,nextprime(Primes_[end]+1))
    #     prime_prod*=Primes_[end]
    # end
    Primes_ZZ=Nemo.ZZ.(Primes_)
    # mod_Values = Dict(p => Vector{Any}(undef,2*k) for p in Primes_)
    mod_l= Dict(p => Any[] for p in Primes_ZZ)
    for m in Primes_
        # println("We are working modulo: ",m)
        G,p = polynomial_ring(Nemo.GF(m),"p") #in honour of panagiotiani
        L = G(1)
        B= G(0)
        deg_=0
        D=G(1)
        for step in 1:2*k 
            # println("WE ARE AT STEP ",step)
            coeff=coefficients(L)
            D_cur=sum(coeff[i]*mod_Values[m][step-i] for i in 0:deg_)
            #println("The current discrepancy is: ",D_cur)
            if D_cur==G(0)
                # println("The updated L is: ",L)
                B=p*B
                #println("The updated B is: ",B)
                #println("The degree stays the same")
            elseif D_cur!=G(0) && 2*deg_<step
                # println("Case 2deg<r")
                deg_=step-deg_
                B_shifted = p*B
                B=L
                #println("The updated B is: ",B_)
                L=L-(D_cur/D)*B_shifted
                #println("The updated degree is: ",deg_)
                D=D_cur
            elseif D_cur!=G(0) && 2*deg_>=step
                # println("Case 2deg>=r")
                B=p*B
                L=L-(D_cur/D)*B
                #println("The updated L is: ",L)
                #println("The updated B is: ",B)
                #println("The updated degree is: ",deg_)
            end
        end
        temp=coefficients(L)
        # println(L)
        # println(temp)
        mod_l[m]=[lift(Nemo.ZZ,temp[i]) for i in 0:k]
        # println(mod_l)
        # println("hi1")
    end
    # println("hi2")
    # println(L)
    l=chinese_remainder(mod_l,Primes_ZZ,max_coeff,k,flag)
    G,p=polynomial_ring(Nemo.QQ,:p)
    return sum([l[i]*p^(k-i+1) for i in 1:k+1])
end

function min_pol_mod_bm_exteucl(box,nvars,k,flag=true)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    p=nextprime(2*nextprime(BigInt(k)^4)+1)
    prime_prod=1
    Primes_=[]
    max_coeff=(evaluate_rat(box,Nemo.QQ.(A))+2-Nemo.QQ(2)^(k-1))^k
    mod_Values = Dict{}()
    while prime_prod<max_coeff
        try 
            mod_Values[p]=[evaluate_mod(box,A,i,p) for i in 1:2*k]
            push!(Primes_,p)
            prime_prod*=Primes_[end]
            p=nextprime(p+1)
        catch err err isa ArgumentError || rethrow()
            println("modulus: ", m, " is unlucky, skipping: ", err.msg)
            p=nextprime(2*p+1)
            continue
        end
    end
    Primes_ZZ=Nemo.ZZ.(Primes_)
    # mod_Values = Dict(p => Vector{Any}(undef,2*k) for p in Primes_)
    mod_l= Dict(p => Any[] for p in Primes_ZZ)
    for m in Primes_
        G,p = polynomial_ring(Nemo.GF(m),"p") #in honour of panagiotiani

        R_0=p^(2*k)
        R_1=sum(mod_Values[m][2*k-i]p^i for i in 0:2*k-1)
        V_0=G(0)
        V_1=G(1)
        while k<=degree(R_1)
            Q,R=divrem(R_0,R_1)
            V=V_0-Q*V_1
            R_0=R_1
            R_1=R
            V_0=V_1
            V_1=V
            # println("step: ",degree(V_1))
        end
        V_1=V_1/coefficients(V_1)[end]
        temp=coefficients(V_1)
        # println("This is temp end: ",temp[end])
        mod_l[m]=[lift(Nemo.ZZ,temp[i]) for i in 0:k]
        # println(mod_l)
        # println("hi1")
    end
    # println("hi2")
    # println(L)
    l=chinese_remainder(mod_l,Primes_ZZ,max_coeff,k,flag)
    G,p=polynomial_ring(Nemo.QQ,:p)
    return sum([l[i]*p^(i-1) for i in 1:k+1])
end

function exponents_of_pol(L,nvars,k)
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    var_names = ["x$i" for i in 0:nvars-1]
    R,x = laurent_polynomial_ring(Nemo.QQ,var_names)
    mis=roots(L)
    # println("mis: ",mis)
    # println("hi3")
    ExpN=[Primes.factor(Int(numerator(i))) for i in mis]
    # println("hi4")
    ExpD=[Primes.factor(Int(denominator(i))) for i in mis]
    # println("hi5")
    Exp=[ (is_empty(ExpN[i][A[j]]) ? 0 : ExpN[i][A[j]] ) - (is_empty(ExpD[i]) ? 0 : ExpD[i][A[j]] ) for i in 1:k, j in 1:nvars ]
    # println("hi6",)
    return sum(prod(x[j]^Exp[i,j] for j in 1:nvars) for i in 1:k)
end

function check_bounded(box,nvars,n)
    for i in 1:n
        
    end
end