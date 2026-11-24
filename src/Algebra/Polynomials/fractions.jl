# Rational functions of the family Polynomial{C,E,V}: quotients of two polynomials of the same
# coefficient domain, exponent domain and variables kind. Part of alcyon.Algebra.Polynomials.
# Author: Zafeirakis Zafeirakopoulos (2026).
#
# (The rational generating functions of alcyon.Algebra, sums of c x^a / Π (1 - x^b), are a
# different representation: src/Algebra/rational_functions.jl.)
# The simplification with symbolic exponents (Watt's extension algorithm for the GCD of symbolic
# polynomials) is in symbolic_factorization.jl, the second loading stage.

using ...Citation: cite      # the papers implemented here, cited inside the functions

"""
    RationalFunction{C,E,V}

The rational functions `num / den` with numerator and denominator in the family
[`Polynomial`](@ref)`{C,E,V}`: coefficients in `C`, exponents in `E`, variables `V`
(`Univariate` or `Multivariate`); e.g. `RationalFunction{QQ,NN,Univariate}`,
`RationalFunction{QQ,Symbolic{ZZ},Multivariate}` (symbolic exponents). Concrete types carry the
polynomial types of the numerator and the denominator as further parameters.

    RationalFunction(num, den)
    num // den

`numerator(r)`, `denominator(r)`; arithmetic `+ - * /` with rational functions, polynomials of
the family and numbers; `r == s` compares `num(r) den(s)` with `num(s) den(r)`; `r(x...)`
evaluates (exactly at rationals). `simplify(r)` divides out the gcd of numerator and
denominator (Nemo-backed polynomials, exponents in `NN`); quotients are not reduced
automatically. Mixing a univariate and a multivariate polynomial gives a `Multivariate`
rational function. With symbolic parameters, `substitute` (alcyon.Arithmetic) substitutes in
both.

# Examples
```julia
using alcyon
using alcyon.Algebra.Polynomials: UnivariatePolynomial, RationalFunction, simplify
x = UnivariatePolynomial([0, 1])          # x
r = (x^2 - 1) // (x - 1)                  # a RationalFunction{QQ,NN,Univariate}
simplify(r)                               # (x + 1) // 1
r(3)                                      # 4//1
```
"""
struct RationalFunction{C,E,V,N<:Polynomial{C,E,V},D<:Polynomial{C,E,V}}
    num::N
    den::D
    function RationalFunction(num::N, den::D, ::Val{:checked}) where {C,E,V,N<:Polynomial{C,E,V},D<:Polynomial{C,E,V}}
        iszero(den) && throw(DivideError())
        return new{C,E,V,N,D}(num, den)
    end
end

# The quotient of two polynomials of the family with the same coefficient and exponent domains.
# A univariate and a multivariate polynomial, or two univariate polynomials in different
# variables, give a Multivariate rational function (both made multivariate).
function RationalFunction(num::Polynomial{C,E}, den::Polynomial{C,E}) where {C,E}
    if variables_kind(num) === variables_kind(den) && !_different_variables(num, den)
        return RationalFunction(num, den, Val(:checked))
    end
    return RationalFunction(_multivariate_member(num), _multivariate_member(den), Val(:checked))
end
_multivariate_member(p::UnivariatePolynomial) = multivariate(p)
_multivariate_member(p::MultivariatePolynomial) = p
_multivariate_member(p::SparsePolynomial{C,E,Univariate}) where {C,E} =
    SparsePolynomial{C,E,Multivariate}(p.vars, p.terms)
_multivariate_member(p::SparsePolynomial{C,E,Multivariate}) where {C,E} = p
# two univariate polynomials in different variables (a constant has no variable)
_different_variables(a, b) = false
function _different_variables(a::Polynomial{C,E,Univariate}, b::Polynomial{C,E,Univariate}) where {C,E}
    va, vb = _univariate_var(a), _univariate_var(b)
    return va !== nothing && vb !== nothing && va != vb
end
_univariate_var(p::UnivariatePolynomial) = degree(p) > 0 ? var(p) : nothing
_univariate_var(p::SparsePolynomial) = all(t -> all(k -> k isa Number && iszero(k), t.second), p.terms) ? nothing : p.vars[1]

Base.://(num::Polynomial, den::Polynomial) = RationalFunction(num, den)
Base.://(c::Number, den::Polynomial) = (one(den) * c) // den
# (a polynomial // a number scales the polynomial, as for the Nemo-backed polynomials)
Base.://(a::SparsePolynomial, c::Number) = a * (1 // c)

Base.numerator(r::RationalFunction) = r.num
Base.denominator(r::RationalFunction) = r.den
coefficient_domain(::RationalFunction{C,E,V}) where {C,E,V} = C
exponent_domain(::RationalFunction{C,E,V}) where {C,E,V} = E
variables_kind(::RationalFunction{C,E,V}) where {C,E,V} = V
Base.broadcastable(r::RationalFunction) = Ref(r)

Base.:+(a::RationalFunction, b::RationalFunction) = (a.num * b.den + b.num * a.den) // (a.den * b.den)
Base.:-(a::RationalFunction, b::RationalFunction) = (a.num * b.den - b.num * a.den) // (a.den * b.den)
Base.:*(a::RationalFunction, b::RationalFunction) = (a.num * b.num) // (a.den * b.den)
Base.:/(a::RationalFunction, b::RationalFunction) = (a.num * b.den) // (a.den * b.num)
Base.://(a::RationalFunction, b::RationalFunction) = a / b
Base.:-(a::RationalFunction) = (-a.num) // a.den
Base.inv(a::RationalFunction) = a.den // a.num
function Base.:^(a::RationalFunction, n::Integer)
    n >= 0 ? (a.num^n) // (a.den^n) : (a.den^(-n)) // (a.num^(-n))
end

# with polynomials of the family and numbers
_as_fraction(p::Polynomial) = p // one(p)
_as_fraction(r::RationalFunction) = r
for op in (:+, :-, :*, :/)
    @eval begin
        Base.$op(a::RationalFunction, p::Polynomial) = $op(a, _as_fraction(p))
        Base.$op(p::Polynomial, a::RationalFunction) = $op(_as_fraction(p), a)
        Base.$op(a::RationalFunction, c::Number) = $op(a, _as_fraction(one(a.den) * c))
        Base.$op(c::Number, a::RationalFunction) = $op(_as_fraction(one(a.den) * c), a)
    end
end

Base.:(==)(a::RationalFunction, b::RationalFunction) = a.num * b.den == b.num * a.den
Base.:(==)(a::RationalFunction, p::Polynomial) = a.num == p * a.den
Base.:(==)(p::Polynomial, a::RationalFunction) = a == p
Base.:(==)(a::RationalFunction, c::Number) = a.num == a.den * c
Base.:(==)(c::Number, a::RationalFunction) = a == c
Base.iszero(a::RationalFunction) = iszero(a.num)
Base.zero(a::RationalFunction) = zero(a.num) // one(a.den)
Base.one(a::RationalFunction) = one(a.num) // one(a.den)

# evaluation: the quotient of the values (exact at rationals); univariate at a value, in general
# at `:variable => value` pairs
(r::RationalFunction{C,E,Univariate})(x) where {C,E} = _quotient(_value(r.num, x), _value(r.den, x))
(r::RationalFunction)(prs::Pair{Symbol}...) = _quotient(_value(r.num, prs), _value(r.den, prs))
function _quotient(n, d)
    iszero(d) && throw(DivideError())
    return _exact_quotient(n, d)
end
_value(p::UnivariatePolynomial, x) = p(x)
_value(p::SparsePolynomial, x) = p(x)
_value(p::UnivariatePolynomial, prs::Tuple) = degree(p) <= 0 ? constant_value(p) : evaluate(p, _pair_for(var(p), prs))
function _value(p::MultivariatePolynomial, prs::Tuple)
    foreach(v -> _pair_for(v, prs), vars(p))     # a value for every variable that occurs
    return evaluate(p, prs...)
end
_value(p::SparsePolynomial, prs::Tuple) = p((last(_pair_for(v, prs)) for v in p.vars)...)
function _pair_for(v::Symbol, prs)
    i = findfirst(pr -> first(pr) === v, prs)
    i === nothing && throw(ArgumentError("no value for the variable $v"))
    return prs[i]
end
_exact_quotient(a::Union{Integer,Rational}, b::Union{Integer,Rational}) = a // b
_exact_quotient(a, b) = a / b

"""
    simplify(r::RationalFunction) -> RationalFunction

`r` with the gcd of its numerator and denominator divided out: for Nemo-backed polynomials
(exponents in `NN`) the gcd of Nemo; for sparse polynomials (symbolic or Laurent exponents)
Watt's maximal uniform gcd, see the method in `symbolic_factorization.jl`. See also
[`factor`](@ref)`(r; form)` for the factored forms of a rational function.
"""
function simplify(r::RationalFunction{C,E,V,N,D}) where {C,E,V,N<:Union{UnivariatePolynomial,MultivariatePolynomial},
                                                          D<:Union{UnivariatePolynomial,MultivariatePolynomial}}
    g = gcd(r.num, r.den)
    num, den = divide_exact(r.num, g), divide_exact(r.den, g)
    return num // den
end

# the sparse case: lift the symbolic powers to new variables (see the docstring)
_to_sparse(p::SparsePolynomial) = p
_to_sparse(p::UnivariatePolynomial) = SparsePolynomial{coefficient_domain(p),_Algebra.NN,Univariate}(p)
_to_sparse(p::MultivariatePolynomial) = SparsePolynomial{coefficient_domain(p),_Algebra.NN,Multivariate}(p)

# the simplification of sparse rational functions (symbolic or Laurent exponents) is defined in
# symbolic_factorization.jl, the second loading stage (it needs the symbolic values of
# alcyon.Arithmetic): `simplify(r)` divides out Watt's maximal uniform gcd.

function Base.show(io::IO, r::RationalFunction)
    print(io, "(", r.num, ") // (", r.den, ")")
end
