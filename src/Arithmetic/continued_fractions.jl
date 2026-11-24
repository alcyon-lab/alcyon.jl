# Continued fractions: lazy continued-fraction arithmetic (Gosper), continued-fraction
# expansions of real algebraic numbers, convergents. Part of alcyon.Arithmetic.
# Authors and origin:
#  - h sabri, RootIsolation:
#    * src/AlgebraicNumbers/AlgebraicNumber.jl of the alcyon-lab RootIsolation branch (this
#      file, moved with git mv; module AlgebraicNumber): ContinuedFraction, its +, -, *, /
#      (Gosper's bihomographic algorithm), to_rational, compute, compute_next_convergent and the
#      continued fraction of the positive root of a polynomial (since the reorganization by
#      concept the latter is ContinuedFraction of the RootOf of that root, defined in
#      alcyon.Algebra.Polynomials.RootIsolation, real_solving.jl, because it needs solve_1);
#    * the newer julia/src/AlgebraicNumbers/AlgebraicNumber.jl of hsabri75/rootisolation (which
#      did not load): the generator form ContinuedFraction(f::Function), merged here;
#    * julia/src/Vincent/Vincent.jl: recursiveFraction, getConvergents, getInterval.
#  - the SLV port (original Maple author not recorded), src/upoly.jl: simplest_rational_between.
#  - consolidation step 2 (2026): one flat implementation in alcyon.Arithmetic (the module
#    AlgebraicNumber is an alias, see compat.jl of alcyon.Algebra.Polynomials), the Operation
#    struct renamed CFOperation (alcyon.Algebra has an Operation), polynomials of
#    alcyon.Algebra.Polynomials, Base.iterate, and the conversions with RootOf
#    (continued_fraction(alpha, n), ContinuedFraction(alpha)).
#  Bugs fixed in consolidation step 2: ContinuedFraction(::Array) (a missing comma), == (it
#  compared the mutable operation states by identity), isZero (read a non-existent field), the
#  expansion of a polynomial root (the sign count skipped the constant term: x^2 - 2 gave
#  [0, 0, ...]), and the generator constructor (undefined `CF`, unbound type parameter).

"""
State of Gosper's bihomographic operation `(a + ax x + ay y + axy xy) / (b + bx x + by y + bxy xy)`
on two continued fractions x, y (h sabri's `Operation`).
"""
mutable struct CFOperation{T}
    a::T
    ax::T
    ay::T
    axy::T
    b::T
    bx::T
    by::T
    bxy::T
end

function CFOperation(array::MArray{Tuple{2,4},T}) where {T<:Number}
    return CFOperation{T}(array[1, 1], array[1, 2], array[1, 3], array[1, 4], array[2, 1], array[2, 2], array[2, 3], array[2, 4])
end
# fixed in consolidation step 2: compared by value (was identity, so equal fractions differed)
Base.:(==)(x::CFOperation, y::CFOperation) =
    (x.a, x.ax, x.ay, x.axy, x.b, x.bx, x.by, x.bxy) == (y.a, y.ax, y.ay, y.axy, y.b, y.bx, y.by, y.bxy)

"""
    ContinuedFraction

A (possibly infinite, lazily computed) simple continued fraction `[a0; a1, a2, ...]` (h sabri's
AlgebraicNumber). The terms computed so far are in `convergents` (the partial quotients);
`compute_next_convergent(cf)` computes one more, `iterate` runs over them.

    ContinuedFraction(n)                  # an integer
    ContinuedFraction(num, den)           # a rational number
    ContinuedFraction([a0, a1, ...])      # given terms (finite)
    ContinuedFraction(p::UnivariatePolynomial)   # the largest positive root of p (see below)
    ContinuedFraction(f::Function)        # terms produced by successive calls f()
    ContinuedFraction(alpha::RootOf)      # the real algebraic number alpha
    x + y, x - y, x * y, x / y            # lazy arithmetic (Gosper's algorithm)

`ContinuedFraction(p)` for a polynomial `p` (alcyon's or a Polynomials.jl polynomial) is the
continued fraction of the largest positive real root of `p` (an error if there is none):
`ContinuedFraction(alpha)` of that root, found by `solve_1` (this method is defined in
`alcyon.Algebra.Polynomials.RootIsolation`, which is loaded after alcyon.Arithmetic). A rational
root gives a finite continued fraction.
"""
mutable struct ContinuedFraction{T}
    convergents::Array{T,1}
    op::Union{Nothing,CFOperation{T}}
    x::Union{Nothing,ContinuedFraction}
    y::Union{Nothing,ContinuedFraction}
    ready::Bool
    ix::Int
    iy::Int
    next::Union{Nothing,Function}     # from the newer hsabri75/rootisolation version
end

function Base.:+(x::ContinuedFraction, y::ContinuedFraction)
  return add(x, y)
end
function Base.:-(x::ContinuedFraction, y::ContinuedFraction)
  return subtract(x, y)
end
function Base.:*(x::ContinuedFraction, y::ContinuedFraction)
  return multiply(x, y)
end
function Base.:/(x::ContinuedFraction, y::ContinuedFraction)
  return divide(x, y)
end

function Base.:(==)(x::ContinuedFraction, y::ContinuedFraction)
  n = max(length(x.convergents), length(y.convergents))
  if (length(x.convergents) == n)
    for i = 1:n-length(y.convergents)
      compute_next_convergent(y)
    end
  else
    for i = 1:n-length(x.convergents)
      compute_next_convergent(x)
    end
  end
  if (x.convergents != y.convergents || x.ready != y.ready || x.op != y.op || x.x != y.x || x.y != y.y)
    return false
  end
  return true
end

"""    isZero(cf) -- true if the continued fraction is known to be 0"""
function isZero(cf::ContinuedFraction{T}) where {T}
  # fixed in consolidation step 2: read the non-existent field cf.matrix (and printed)
  if (length(cf.convergents) >= 1)
    if (cf.convergents[1] == 0 && cf.ready && length(cf.convergents) == 1)
      return true
    end
  elseif (cf.op !== nothing)
    if (cf.op.a == 0 && cf.x === nothing && cf.y === nothing)
      return true
    end
  end
  return false
end

_zero_op(::Type{T}) where {T} = CFOperation(MArray{Tuple{2,4},T}([T(0) T(0) T(0) T(0); T(0) T(0) T(0) T(0)]))

# ContinuedFraction(p::UnivariatePolynomial) and ContinuedFraction(p::Polynomials.Polynomial), the
# continued fraction of the largest positive root of p, are defined in
# alcyon.Algebra.Polynomials.RootIsolation (real_solving.jl): since the reorganization by concept
# they are ContinuedFraction(alpha::RootOf) (below) of that root, found by solve_1 (h sabri's own
# expansion of the polynomial, _compute_next_convergent_polynom with the root bounds _cf_bounds,
# repeated what ContinuedFraction(::RootOf) does).

function ContinuedFraction(el::T) where {T<:Number}
  return ContinuedFraction{T}([T(el)], _zero_op(T), nothing, nothing, true, 1, 1, nothing)
end

function ContinuedFraction(numerator::T, denominator::T) where {T<:Number}
  return ContinuedFraction{T}([], CFOperation(MArray{Tuple{2,4},T}([T(numerator) T(0) T(0) T(0); T(denominator) T(0) T(0) T(0)])), nothing, nothing, false, 1, 1, nothing)
end
ContinuedFraction(numerator::Number, denominator::Number) = ContinuedFraction(promote(numerator, denominator)...)

function ContinuedFraction(a::Array{T,1}) where {T<:Number}
  # fixed in consolidation step 2: a comma was missing (`Operation(...)nothing`)
  return ContinuedFraction{T}(a, _zero_op(T), nothing, nothing, true, 1, 1, nothing)
end

"""
    ContinuedFraction(f::Function; T = BigInt)

The continued fraction whose terms are the successive values of `f()`; `f` returns `nothing`
when there are no more terms. (From the newer hsabri75/rootisolation version, where it did
not load; fixed in consolidation step 2.)
"""
function ContinuedFraction(f::Function; T::Type = BigInt)
  return ContinuedFraction{T}(T[], nothing, nothing, nothing, false, 1, 1, f)
end

function getCFGenericParameter(a::ContinuedFraction{T1}) where {T1}
  return T1
end

function add(a::ContinuedFraction, b::ContinuedFraction)
  T = getCFGenericParameter(a)
  return ContinuedFraction{T}([], CFOperation(MArray{Tuple{2,4},T}([T(0) T(1) T(1) T(0); T(1) T(0) T(0) T(0)])), a, b, false, 1, 1, nothing)
end

function subtract(a::ContinuedFraction, b::ContinuedFraction)
  T = getCFGenericParameter(a)
  return ContinuedFraction{T}([], CFOperation(MArray{Tuple{2,4},T}([T(0) T(1) T(-1) T(0); T(1) T(0) T(0) T(0)])), a, b, false, 1, 1, nothing)
end

function multiply(a::ContinuedFraction, b::ContinuedFraction)
  T = getCFGenericParameter(a)
  return ContinuedFraction{T}([], CFOperation(MArray{Tuple{2,4},T}([T(0) T(0) T(0) T(1); T(1) T(0) T(0) T(0)])), a, b, false, 1, 1, nothing)
end

function divide(a::ContinuedFraction, b::ContinuedFraction)
  T = getCFGenericParameter(a)
  return ContinuedFraction{T}([], CFOperation(MArray{Tuple{2,4},T}([T(0) T(1) T(0) T(0); T(0) T(0) T(1) T(0)])), a, b, false, 1, 1, nothing)
end

"""The maximal number of terms `to_rational` computes (100 in the RootIsolation branch, 20
in the newer version)."""
const iteration_limit_to_rational = Ref(100)

"""    to_rational(cf) -- the value of the (first terms of the) continued fraction"""
function to_rational(cf::ContinuedFraction{T}) where {T}
  count = 0
  while (!cf.ready && count < iteration_limit_to_rational[])
    compute_next_convergent(cf)
    count = count + 1
  end

  i = size(cf.convergents)[1]
  x = Rational(cf.convergents[i])
  i = i - 1
  while i > 0
    y, j = iterate(cf, i)
    i = i - 1
    x = Rational(y) + 1 / x
  end
  return x
end

"""    compute(cf) -- compute all terms (does not return for an infinite fraction)"""
function compute(cf::ContinuedFraction{T}) where {T}
  while !cf.ready
    compute_next_convergent(cf)
  end
end

Base.IteratorSize(::Type{<:ContinuedFraction}) = Base.SizeUnknown()
Base.eltype(::Type{ContinuedFraction{T}}) where {T} = T

# We could also allow infinite iteration by returning Inf after some point
# But this would make impossible to reverse iterate for to_rational
function Base.iterate(cf::ContinuedFraction{T}, state::Int64 = 1) where {T}
  while state > size(cf.convergents)[1]
    if !compute_next_convergent(cf)
      return nothing
    end
  end
  return (cf.convergents[state], state + 1)
end

"""    compute_next_convergent(cf) -> Bool -- compute one more term; false if there is none"""
function compute_next_convergent(cf::ContinuedFraction)
  if (cf.next !== nothing)
    return _compute_next_convergent_function(cf)
  else
    _compute_next_convergent(cf)
  end
end

function _compute_next_convergent_function(cf::ContinuedFraction)
  cf.ready && return false
  a = cf.next()
  if a === nothing
    cf.ready = true
    return false
  end
  push!(cf.convergents, a)
  return true
end

# (the root bounds _cf_bounds, _kioustelidis, _cauchyII, copies of h sabri's PLB / PUB, and the
# expansion of a polynomial root _compute_next_convergent_polynom were here until the
# reorganization by concept: the bounds are in alcyon.Algebra.Polynomials (root_bounds.jl), the
# expansion is that of ContinuedFraction(::RootOf))

function _compute_next_convergent(cf::ContinuedFraction{T}) where {T}
  # If there are no more convergents to compute, return false
  if cf.ready
    return false
  end

  printDetails = false

  # While not ready to compute the next convergent, ingest
  while true

    # If there are no more convergents to be computed

    if cf.op.b == cf.op.bx == cf.op.by == cf.op.bxy == 0
      break
    end

    # Check if we have operands to ingest from. If not, egest
    if (cf.x == nothing) & (cf.y == nothing)
      break
    end

    r1 = (cf.op.b == 0 ? (cf.op.a == 0 ? NaN : Inf) : floor(cf.op.a / cf.op.b))
    r2 = (cf.op.bx == 0 ? (cf.op.a == 0 ? NaN : Inf) : floor(cf.op.ax / cf.op.bx))
    r3 = (cf.op.by == 0 ? (cf.op.a == 0 ? NaN : Inf) : floor(cf.op.ay / cf.op.by))
    r4 = (cf.op.bxy == 0 ? (cf.op.a == 0 ? NaN : Inf) : floor(cf.op.axy / cf.op.bxy))

    # Ready to egest
    if ((r1 == r2) & (r1 == r3) & (r1 == r4))
      break
    end



    # Choose x or y
    if (!((cf.op.b == 0) | (cf.op.bx == 0) | (cf.op.by == 0)) ? abs(r2 - r1) > abs(r3 - r1) : ((cf.op.b == 0) & (cf.op.bx != 0) & (cf.op.by == 0)) | ((cf.op.b != 0) & (cf.op.bx == 0) & (cf.op.by != 0)))
      if (cf.x.ready & (cf.ix > size(cf.x.convergents)[1])) | (cf.x == nothing)
        cf.op.a = cf.op.ax
        cf.op.b = cf.op.bx
        cf.op.ay = cf.op.axy
        cf.op.by = cf.op.bxy
      else
        p, cf.ix = iterate(cf.x, cf.ix)


        printDetails && print("\ningest x: ", cf.x.convergents, "\t")

        tmp = cf.op.a
        cf.op.a = cf.op.ax
        cf.op.ax = tmp + cf.op.ax * p
        tmp = cf.op.ay
        cf.op.ay = cf.op.axy
        cf.op.axy = tmp + cf.op.ay * p
        tmp = cf.op.b
        cf.op.b = cf.op.bx
        cf.op.bx = tmp + cf.op.bx * p
        tmp = cf.op.by
        cf.op.by = cf.op.bxy
        cf.op.bxy = tmp + cf.op.by * p
      end
    else
      if (cf.y.ready & (cf.iy > size(cf.y.convergents)[1])) | (cf.y == nothing)
        cf.op.a = cf.op.ay
        cf.op.b = cf.op.by
        cf.op.ax = cf.op.axy
        cf.op.bx = cf.op.bxy
      else
        p, cf.iy = iterate(cf.y, cf.iy)

        printDetails && print("\ningest y: ", cf.y.convergents, "\t")


        tmp = cf.op.a

        cf.op.a = cf.op.ay


        cf.op.ay = tmp + cf.op.ay * p
        tmp = cf.op.ax
        cf.op.ax = cf.op.axy
        cf.op.axy = tmp + cf.op.axy * p
        tmp = cf.op.b
        cf.op.b = cf.op.by
        cf.op.by = tmp + cf.op.by * p
        tmp = cf.op.bx
        cf.op.bx = cf.op.bxy
        cf.op.bxy = tmp + cf.op.bxy * p

      end
    end
    printDetails && print(cf.op, "\n")
  end


  # Ready to compute next convergent, egest
  r = floor(cf.op.a / cf.op.b)
  printDetails && print("\negest: ", r, "\t")
  printDetails && print(cf.op)
  tmp1 = cf.op.b
  tmp2 = cf.op.bx
  tmp3 = cf.op.by
  tmp4 = cf.op.bxy
  cf.op.b = cf.op.a - r * cf.op.b
  cf.op.bx = cf.op.ax - r * cf.op.bx
  cf.op.by = cf.op.ay - r * cf.op.by
  cf.op.bxy = cf.op.axy - r * cf.op.bxy
  cf.op.a = tmp1
  cf.op.ax = tmp2
  cf.op.ay = tmp3
  cf.op.axy = tmp4
  push!(cf.convergents, r)
  printDetails && print("\t")
  printDetails && print(cf.op)

  # If there are no more convergents to be computed
  if cf.op.b == cf.op.bx == cf.op.by == cf.op.bxy == 0
    cf.ready = true
  end

  return true
end

# ---------------------------------------------------------------------------------------
# convergents (from h sabri's Vincent.jl, RootIsolation)

"""
Calculates convergent by using previous two convergents
"""
function recursiveFraction(f0::Rational, f1::Rational, a::Number)
  p = a * numerator(f1) + numerator(f0)
  q = a * denominator(f1) + denominator(f0)
  return p // q
end

# reorganization by concept: the last two entries of `[1//0; convergents(cf)]` (h sabri's loop
# over recursiveFraction repeated the recurrence of `convergents`); the values are
# Rational{BigInt}
"""
Returns previous and last convergents (0 and inf)
"""
getConvergents(cf::Vector) = [1 // 0; convergents(cf)][end-1:end]

"""
Returns the interval corresponfing to CF
"""
function getInterval(cf::Vector, sign::Int)
  f0, f1 = getConvergents(cf)
  if (sign == 1)
    return [f0, f1]
  else
    return [-f1, -f0]
  end
end

"""
    convergents(terms) -> Vector{Rational{BigInt}}

All convergents `p_k/q_k` of the continued fraction `[a0; a1, ..., an]`.
"""
function convergents(terms::AbstractVector)
  r = Rational{BigInt}[]
  p0, q0, p1, q1 = big(1), big(0), big(terms[1]), big(1)
  push!(r, p1 // q1)
  for a in terms[2:end]
    p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
    push!(r, p1 // q1)
  end
  return r
end
convergents(cf::ContinuedFraction) = convergents(cf.convergents)

# ---------------------------------------------------------------------------------------
# continued fractions of rationals and of real algebraic numbers (consolidation step 2)

"""
    continued_fraction(x::Rational) -> Vector{BigInt}
    continued_fraction(alpha::RootOf, n) -> Vector{BigInt}

The (regular) continued fraction `[a0; a1, a2, ...]` of a rational number (all terms), resp.
the first `n` terms of that of a real algebraic number (fewer if it is rational), computed
exactly from the defining polynomial: `a0 = floor(alpha)`, then `1/(alpha - a0)` is a root of
`reversal(taylor_shift(p, a0))`. For example `continued_fraction(sqrt2, 5) == [1, 2, 2, 2, 2]`.
"""
function continued_fraction(x::Union{Integer,Rational})
  x = Rational{BigInt}(x)
  t = BigInt[]
  while true
    a = floor(BigInt, x)
    push!(t, a)
    x == a && return t
    x = 1 / (x - a)
  end
end
function continued_fraction(alpha::RootOf, n::Integer)
  t = BigInt[]
  a = copy_rootof(alpha)
  while length(t) < n
    if is_rational(a)
      r = get_left(a)
      append!(t, continued_fraction(r))
      return t[1:min(end, n)]
    end
    a0, a = _cf_step(a)
    push!(t, a0)
  end
  return t
end

# floor(alpha) and the RootOf of 1/(alpha - floor(alpha)), alpha an irrational RootOf
function _cf_step(a::RootOf)
  # refine until J lies in [k, k + 1] with J[1] > k (the endpoints of J are not roots)
  while !(floor(BigInt, a.J[1]) == ceil(BigInt, a.J[2]) - 1 && a.J[1] > floor(BigInt, a.J[1]))
    refine!(a, 1)
    is_rational(a) && error("continued_fraction: unexpected rational root")
  end
  a0 = floor(BigInt, a.J[1])
  p = reversal(taylor_shift(a.poly, a0))
  lo = 1 / (a.J[2] - a0)
  hi = 1 / (a.J[1] - a0)
  return a0, rootof(p, a.XX, (lo, hi), a.mult)
end

"""    ContinuedFraction(alpha::RootOf) -- the continued fraction of alpha, computed lazily"""
function ContinuedFraction(alpha::RootOf)
  is_rational(alpha) && return ContinuedFraction(numerator(get_left(alpha)), denominator(get_left(alpha)))
  state = Ref(copy_rootof(alpha))
  done = Ref(false)
  function next()
    done[] && return nothing
    a = state[]
    if is_rational(a)
      done[] = true
      return nothing
    end
    a0, state[] = _cf_step(a)
    return a0
  end
  return ContinuedFraction(next)
end

# ---------------------------------------------------------------------------------------
# simplest rational in an interval (from the SLV port, src/upoly.jl)

"""
    simplest_rational_between(a, b)

The simplest rational number (smallest denominator, then smallest numerator in absolute
value) in the closed interval `[a, b]` (Stern-Brocot / continued fractions).
"""
function simplest_rational_between(a::Rational{BigInt}, b::Rational{BigInt})
    # simplest rational in the closed interval [a, b], a <= b (Stern-Brocot)
    a > b && ((a, b) = (b, a))
    if a <= 0 <= b
        return zero(Rational{BigInt})
    end
    if b < 0
        return -simplest_rational_between(-b, -a)
    end
    fl = floor(a)
    if fl == a
        return Rational{BigInt}(fl)
    end
    if fl + 1 <= b
        return Rational{BigInt}(fl + 1)
    end
    # a and b share integer part
    r = simplest_rational_between(inv(b - fl), inv(a - fl))
    return fl + inv(r)
end
simplest_rational_between(a::Union{Integer,Rational}, b::Union{Integer,Rational}) =
    simplest_rational_between(Rational{BigInt}(a), Rational{BigInt}(b))
