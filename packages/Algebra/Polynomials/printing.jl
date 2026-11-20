# Pretty printing of the polynomials of alcyon. Part of alcyon.Algebra.Polynomials.
# From the SLV port (src/poly.jl, Base.show of MPoly; original Maple author of SLV not
# recorded): terms in decreasing lexicographic order, `c*x^k*y`, rationals as `a/b`.
# Consolidation step 2 (2026): for both types and any coefficient ring.

_coefstring(c::Rational) = denominator(c) == 1 ? string(numerator(c)) : string(numerator(c), "/", denominator(c))
_coefstring(c::Integer) = string(c)
function _coefstring(c)
    s = string(c)
    return occursin(r"[+\-\s]", lstrip(s, '-')) ? "(" * s * ")" : s
end
_isneg(c::Real) = c < 0
_isneg(c) = false

# terms: (coefficient as a Julia value, monomial string), in printing order
function _show_terms(io::IO, terms)
    if isempty(terms)
        print(io, "0"); return
    end
    first = true
    for (c, mono) in terms
        neg = _isneg(c)
        a = neg ? -c : c
        cs = _coefstring(a)
        s = isempty(mono) ? cs : (isone(a) ? mono : cs * "*" * mono)
        if first
            print(io, neg ? "-" : "", s)
        else
            print(io, neg ? " - " : " + ", s)
        end
        first = false
    end
end

_mono(sv, e) = join([k == 1 ? string(sv[i]) : string(sv[i], "^", k) for (i, k) in enumerate(e) if k > 0], "*")

function Base.show(io::IO, p::MultivariatePolynomial)
    sv = AA.symbols(parent(p.p))
    # the backend's lex order: terms come out in decreasing order
    _show_terms(io, [(_tojulia(c), _mono(sv, e)) for (c, e) in zip(AA.coefficients(p.p), AA.exponent_vectors(p.p))])
end

function Base.show(io::IO, u::UnivariatePolynomial)
    v = string(var(u))
    terms = [(_tojulia(AA.coeff(u.p, k)), k == 0 ? "" : k == 1 ? v : string(v, "^", k))
             for k in degree(u):-1:0 if !iszero(AA.coeff(u.p, k))]
    _show_terms(io, terms)
end
