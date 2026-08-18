using Nemo
using Primes

using Nemo

# Parser + evaluator for LattE's `.rat` files (from `latte-count
# --multivariate-generating-function`): a polytope's lattice-point
# generating function, given as an UNSIMPLIFIED sum of rational functions
# (one per vertex tangent-cone triangulation piece):
#     sum_k  ( sum_i c_{k,i} x^{num_ki} )  /  ( prod_j (1 - x^{den_kj}) )
# We parse this into plain numeric data (coefficients + exponent vectors)
# rather than building and JIT-compiling a Julia expression from the source
# text -- for instances with thousands of monomials the latter is far too
# slow to compile, whereas evaluating the parsed data is a handful of
# numeric loops, exactly as cheap as the hand-written blackboxes it
# replaces.
#
# With LattE's default Barvinok decomposition into unimodular cones (i.e.
# *without* `--no-decomposition`), each cone contributes a signed term, and
# LattE pre-combines repeated same-sign monomials within a numerator into a
# single `(-N)*monomial` atom rather than N separate `-monomial` summands --
# a bare monomial (no numeric prefix) still means coefficient +1, as with
# `--no-decomposition` output, where every coefficient is 1.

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

"""
    parse_monomial(s, nvars) -> (coef, exponents)

Parse a `*`-separated numerator summand into its integer coefficient
(1 if no numeric atom is present) and its exponent vector.
"""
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

"""
    load_rat_blackbox(path)

Returns `(; honest, nvars)` where `honest(pt)` evaluates the polytope's
generating function (as parsed from the `.rat` file at `path`) at `pt`
(a Vector of Nemo.QQ-convertible values), using exact rational arithmetic.
"""
function load_rat_blackbox(path::AbstractString)
    rf = parse_rat(path)
    honest(pt) = evaluate(rf, Nemo.QQ.(pt))
    return (; honest, nvars=rf.nvars)
end


"""
    evaluate_mod(rf::RatFunction, b::AbstractVector{<:Integer}, p::Integer, m::Integer) -> Integer

Evaluate `rf` at the point `x[j] = b[j]^p` modulo `m`, *without* ever
forming the exact `b[j]^p` (which can have thousands of digits once `p`
grows). `m` is assumed prime, so by Fermat's little theorem
`b[j]^(m-1) ≡ 1 (mod m)` whenever `gcd(b[j], m) = 1` -- so a monomial's
contribution `(b[j]^p)^e[j] = b[j]^(p*e[j])` only needs the exponent
`p*e[j]` reduced mod `m-1` before a single small `powermod`, regardless of
how large `p` or `e[j]` are. Throws an `ArgumentError` (naming the unlucky
prime) if some `b[j]` is not invertible mod `m` and is needed at a
negative exponent, or if the combined denominator is not invertible mod
`m`.
"""
function evaluate_mod(rf::RatFunction, b::AbstractVector{<:Integer}, p::Integer, m::Integer)

    nums = []
    dens = []

    for t in rf.terms
        # println(nums,dens)
        numvalN = 0
        numvalD = 1
        for (c, e) in t.num

            numN = 1
            numD = 1

            for j in 1:rf.nvars
                if  e[j] < 0 
                    numD = mod(numD * b[j]^(div(-p * e[j],m) + mod(-p * e[j], m )), m)
                else 
                    numN = mod(numN * b[j]^(div(p * e[j],m) + mod(p * e[j], m )), m)
                end
                
            end
            numvalN = mod(numvalN * numD + numvalD * mod(c, m) * numN  , m)
            numvalD = mod(numvalD * numD,  m)
            
        end

            # TODO Is it really a problem
        if gcd(numvalD, m) != 1
            throw(ArgumentError("evaluate_mod: unlucky prime m=$m, combined denominator $numvalD is not invertible mod $m"))
        end

        newN = mod( numvalN * invmod(numvalD, m),m)

        if newN != 0
            
            denvalN = 1
            denvalD = 1
            for e in t.den

                denN = 1
                denD = 1

                for j in 1:rf.nvars
                    if  e[j] < 0 
                        denD = mod(denD * b[j]^(div(-p * e[j],m) + mod(-p * e[j], m )), m)
                    else 
                        denN = mod(denN * b[j]^(div(p * e[j],m) + mod(p * e[j], m )), m)
                    end
                    
                end
                denvalN = mod(denvalN*(denD - denN)  , m)
                denvalD = mod(denvalD*denD,  m)
                
            end

            if gcd(denvalD, m) != 1
                throw(ArgumentError("evaluate_mod: unlucky prime m=$m, combined denominator $denvalD is not invertible mod $m"))
            end
            # println("denvalN", denvalN)
            # println("denvalD", denvalD)
            # println("invmod(denvalD, m)", invmod(denvalD, m))
            
            newD = mod( denvalN * invmod(denvalD, m),m)

            if newD==newN
                push!(dens, 1)
                push!(nums, 1)    
            else
                push!(dens, newD)
                push!(nums, newN)
            end
        end
    end

    N = nums[1]
    D = dens[1]
    for i in 2:length(nums)
        N = mod( N * dens[i] + D * nums[i]  ,m)
        D = mod( D * dens[i]  ,m)
    end

    # facts = [ mod(prod([ (i==j ? 1 : dens[j]) for j in 1:length(rf.terms) ]),m) for (i, t) in enumerate(rf.terms) ]
    
    # N = mod(sum([ mod(facts[i]* n, m) for (i,n) in enumerate(nums) ]),m)

    # D = mod(prod(dens),m)

    # println("numerator: ", N, "   denominator: ", D)
    # Check D's invertibility BEFORE the N==0 shortcut: if two terms' own
    # (per-term) denominators both vanish mod m -- a spurious pole that
    # only cancels once the whole sum is combined -- every cofactor picks
    # up at least one zero, so N comes out 0 too. That's a 0/0 unlucky
    # prime, not a genuine zero, and must not be reported as one.
    gcd(D, m) == 1 || throw(ArgumentError("evaluate_mod: unlucky prime m=$m, combined denominator $D is not invertible mod $m"))
    if N==0
        return 0
    end
    return mod(N * invmod(D, m), m)
end

"""
    estimate_max_value(rf::RatFunction, primes::AbstractVector{<:Integer}, k::Integer)

Analytic estimate of `max_{i=1}^{k} |f(pt_i)|` where `f = rf` and
`pt_i = primes.^i`, computed directly from `rf`'s exponent data instead of
evaluating `rf` anywhere. Unique factorization makes the "weight"
`μ(e) = ∏ⱼ primes[j]^e[j]` of an exponent vector `e` exact and well
defined, so a numerator monomial `c*x^e` scales like `μ(e)^i`, and each
denominator factor `(1 - x^b)` scales like `max(1, μ(b))^i` -- it only
grows with `i` if `μ(b) > 1`, otherwise `x^b -> 0` and the factor just
converges to `1`. The whole function is then dominated, as `i` grows, by
the `(term, numerator monomial)` pair with the largest ratio
`μ(e) / ∏_b max(1, μ(b))`, raised to the `k`-th power. Exact rational
arithmetic throughout, so unlike a numeric extrapolation from a couple of
evaluated points, this can't be thrown off by small-`i` sign cancellation
and doesn't overflow.
"""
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

 function mod_zero_det(blackbox::RatFunction, A::AbstractVector{<:Integer}, t::Integer)
        max_value= 2*estimate_max_value(blackbox, A, 2 * t - 1)
        
        mods = Int[]
        dets = []
        prod_mods = BigInt(1)
        p = Int(maximum(A))
        
        candidate = nextprime(p)
        # TODO Think how to choose primes so that we need less. E.g. take one prime close to sqrt(max_value)

        while prod_mods <= max_value

            m = candidate
            candidate = (p = nextprime(p + 1))

            local mValues
            try
                mValues = [evaluate_mod(blackbox, A, i, m) for i in 1:2*t-1]
            catch err
                err isa ArgumentError || rethrow()
                # println("modulus: ", m, " is unlucky, skipping: ", err.msg)
                continue
            end

            # println("Egine swsta to mod? ", mValues==[ mod(v,m) for v in Values])
            # println("mValues ", mValues)
            # println("Values mod ", [ mod(v,m) for v in Values])
            # println("Values ", Values)
            # println()
            # And construct the matrix V mod m
            M = matrix(Nemo.QQ, t, t, [mValues[i+j-1] for i in 1:t, j in 1:t])
            # TODO change qq to ZZ
            # TODO Get the matrix function and type as arguments instead of hardcoding nemo
            # TODO do not reconstruct the whole matrix every time
            push!(dets, mod(det(M), m))
            push!(mods, m)
            prod_mods *= m
            if dets[end] != 0
                # println("modulus: ", m, " has non zero determinant : ", dets)
                return false
            end
            println("modulus: ", m, " has determinant : ", dets[end])

        end
        # println("moduli", mods)
        # println("determinants: ", dets)
    return maximum(dets)==0
end

### Functions for binary search
function binary_search_for_full_rank_via_dets(blackbox::RatFunction, nvars, Atype="nextprime", det=Nemo.det)

    # We choose the evaluation base point
    if Atype=="nextprime"
        A=[BigInt(nextprime(1,i)) for i in 1:nvars]
    end

    
    # Here we double and construct the matrix to find zero determinant
    t=2 
    while !mod_zero_det(blackbox, A, t)
        # We doubled everything
        println("t is ", t, " and the determinant is non zero")
        t*=2
        println("t is now", t)
    end

    u = t  
    l = t//2

    # Now we have matrix large enough to have a zero determinant, we can use that one. 


    while u-l>1
        m=Int(l+floor(Int,(u-l)/2))
        if mod_zero_det(blackbox, A, m)
            u=m
        else
            l=m
        end
    end
    println("The rank is ", l)
    return l
end



