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

function evaluate(rf::RatFunction, pt::AbstractVector)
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
    honest(pt) = evaluate(rf, Nemo.QQ.(pt))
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
    A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    p=nextprime(t+1)
    U=[A[i]^(p-1) for i in 1:nvars]
    # println("hi1")
    value=evaluate_(box,Nemo.QQ.(U))
    
    v_mod=mod(value,p)
    println("number of value: ",p-1)
    println("value: ",value)
    println("modular value: ",v_mod)
    t=2*max(v_mod,t)
    while true
        # println("hi2")
        p=nextprime(t+1)
        U=[A[i]^(p-1) for i in 1:nvars]
        value=evaluate_(box,Nemo.QQ.(U))
        if v_mod==mod(value,p)
            t=v_mod
            break
        end
        v_mod=mod(value,p)
        println("number of value: ",p-1)
        println("value: ",value)
        println("modular value: ",v_mod)
        t=2*max(v_mod,t)
    end
    return t
end