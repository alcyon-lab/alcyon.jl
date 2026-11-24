# Tests of the family Polynomial{C,E,V} of alcyon.Algebra.Polynomials (2026): the domain
# parameters of the Nemo-backed types (Polynomials.jl, univariate.jl, multivariate.jl), the sparse
# polynomials with symbolic or negative exponents (sparse_polynomials.jl; the symbolic methods in
# src/Arithmetic/symbolic.jl) and the rational functions RationalFunction{C,E,V} (fractions.jl).
# Written for alcyon (2026) by Zafeirakis Zafeirakopoulos.

using Test
using alcyon
const PF = alcyon.Algebra.Polynomials
const Ar = alcyon.Arithmetic
const QQ, ZZ, NN = alcyon.Algebra.QQ, alcyon.Algebra.ZZ, alcyon.Algebra.NN
const Univariate, Multivariate = PF.Univariate, PF.Multivariate

@testset "the family Polynomial{C,E,V}" begin
    @testset "the Nemo-backed types" begin
        x = PF.UnivariatePolynomial([0, 1])
        y = PF.polyvar(:y)
        @test x isa PF.Polynomial{QQ,NN,Univariate} && x isa PF.UnivariatePolynomial{PF.Nemo.QQPolyRingElem,QQ}
        @test y isa PF.Polynomial{QQ,NN,Multivariate} && y isa PF.MultivariatePolynomial{PF.Nemo.QQMPolyRingElem,QQ}
        @test PF.coefficient_domain(x) === QQ && PF.exponent_domain(x) === NN && PF.variables_kind(y) === Multivariate
        # the backend type stays the first parameter
        @test x isa PF.UnivariatePolynomial{PF.Nemo.QQPolyRingElem}
        z = PF.UnivariatePolynomial([1, 2]; base = PF.Nemo.ZZ)
        @test z isa PF.Polynomial{ZZ,NN,Univariate} && !(z isa PF.UnivariatePolynomial{PF.Nemo.QQPolyRingElem,QQ})
        @test PF.polyvar(:w; base = PF.Nemo.ZZ) isa PF.Polynomial{ZZ,NN,Multivariate}
        @test x + y isa PF.Polynomial{QQ,NN,Multivariate}
        @test zero(PF.UnivariatePolynomial{PF.Nemo.QQPolyRingElem,QQ}) == 0 && one(PF.MultivariatePolynomial{PF.Nemo.QQMPolyRingElem,QQ}) == 1
        @test convert(PF.UnivariatePolynomial{PF.Nemo.QQPolyRingElem,QQ}, 3) == 3
        # the algebraic numbers as coefficients
        K = PF.Nemo.QQBarField()
        @test PF.UnivariatePolynomial([K(2), K(1)]; base = K) isa PF.Polynomial{alcyon.Algebra.AA,NN,Univariate}
        # dispatch on the family
        f(::PF.Polynomial{C,NN}) where {C} = C
        @test f(x) === QQ && f(z) === ZZ
    end

    @testset "sparse polynomials: symbolic exponents" begin
        x = PF.sparse_polyvar(:x; exponents = Ar.Symbolic{ZZ})
        y = PF.sparse_polyvar(:y; exponents = Ar.Symbolic{ZZ})
        @test x isa PF.Polynomial{QQ,Ar.Symbolic{ZZ},Univariate} && x isa PF.SparsePolynomial
        p = x^Ar.Symbolic{ZZ}(:n) - 1
        @test p isa PF.Polynomial{QQ,Ar.Symbolic{ZZ},Univariate} && length(PF.terms(p)) == 2
        @test Ar.issymbolic(p) && sprint(show, p) == "x^n - 1"
        # exponents in the affine normal form: equal exponents are added
        @test x^Ar.Symbolic{ZZ}(:n) * x^Ar.Symbolic{ZZ}(:n) == x^Ar.Symbolic{ZZ}(:(2n))
        @test x^Ar.Symbolic{ZZ}(:n) * x == x^Ar.Symbolic{ZZ}(:(n + 1))
        @test x^Ar.Symbolic{ZZ}(:n) - x^Ar.Symbolic{ZZ}(:(n + 0)) == 0 && iszero(x^Ar.Symbolic{ZZ}(:n) - x^Ar.Symbolic{ZZ}(:n))
        @test (x^Ar.Symbolic{ZZ}(:n))^2 == x^Ar.Symbolic{ZZ}(:(2n))
        m = x^Ar.Symbolic{ZZ}(:(2t - 1)) * y^Ar.Symbolic{ZZ}(:s) + x * y
        @test m isa PF.Polynomial{QQ,Ar.Symbolic{ZZ},Multivariate} && PF.vars(m) == [:x, :y]
        # substitution of the parameters, then a Nemo-backed polynomial
        q = Ar.substitute(p, :n => 3)
        @test !Ar.issymbolic(q) && PF.UnivariatePolynomial(q) == PF.UnivariatePolynomial([-1, 0, 0, 1])
        @test q(2) == 7
        mq = Ar.substitute(m, Dict(:t => 1, :s => 2))
        @test PF.MultivariatePolynomial(mq) == PF.polyvar(:x) * PF.polyvar(:y)^2 + PF.polyvar(:x) * PF.polyvar(:y)
        @test_throws ArgumentError p(2)                                      # n has no value
        @test_throws ArgumentError PF.UnivariatePolynomial(p)
        @test_throws ArgumentError PF.UnivariatePolynomial(Ar.substitute(p, :n => -1))
        @test_throws ArgumentError (x + 1)^Ar.Symbolic{ZZ}(:n)                             # not a monomial
        # from a Nemo-backed polynomial, to raise it to symbolic powers
        u = PF.SparsePolynomial{QQ,Ar.Symbolic{ZZ},Multivariate}(PF.polyvar(:u) * PF.polyvar(:v) + 2)
        @test u isa PF.Polynomial{QQ,Ar.Symbolic{ZZ},Multivariate} && length(PF.terms(u)) == 2
        @test PF.SparsePolynomial{QQ,NN,Univariate}(PF.UnivariatePolynomial([1, 0, 3])) ==
              3 * PF.sparse_polyvar(:x)^2 + 1
    end

    @testset "sparse polynomials: Laurent (exponents in ZZ), symbolic coefficients" begin
        L = PF.sparse_polyvar(:x; exponents = ZZ)
        @test (L^-1 + L) * L == L^2 + 1
        @test inv(2 * L^3) == (1 // 2) * L^-3
        @test (L^-2)(2 // 1) == 1 // 4
        @test_throws DomainError inv(PF.sparse_polyvar(:x))          # NN: a RationalFunction
        @test_throws DomainError inv(L + 1)                          # not a monomial
        @test_throws ArgumentError PF.SparsePolynomial{QQ,NN,Univariate}([:x], [1 => [-1]])
        a = Ar.Symbolic{QQ}(:a)
        z = PF.sparse_polyvar(:z; coefficients = Ar.Symbolic{QQ})
        w = a * z^2 - z + 1
        @test w isa PF.Polynomial{Ar.Symbolic{QQ},NN,Univariate} && Ar.issymbolic(w)
        @test Ar.substitute(w, :a => 2)(3) == 2 * 9 - 3 + 1
        @test a * z - a * z == 0
        @test_throws ArgumentError PF.SparsePolynomial{QQ,NN,Univariate}([:x, :y], [1 => [1, 0]])
    end

    @testset "rational functions RationalFunction{C,E,V}" begin
        x = PF.UnivariatePolynomial([0, 1])
        r = (x^2 - 1) // (x - 1)
        @test r isa PF.RationalFunction{QQ,NN,Univariate}
        @test numerator(r) == x^2 - 1 && denominator(r) == x - 1
        @test PF.simplify(r) == x + 1 && denominator(PF.simplify(r)) == 1
        @test r == x + 1 && r(3) == 4 && r(1 // 2) == 3 // 2
        @test r + 1 == x + 2 && 2 * r == 2x + 2 && r - r == 0 * r && iszero(r - r)
        @test inv(r) * r == 1 && r^2 == (x + 1)^2 && r^-1 == 1 // (x + 1)
        @test (1 // x) + (1 // (x + 1)) == (2x + 1) // (x^2 + x)
        @test_throws DivideError x // (x - x)
        @test_throws DivideError (1 // (x - 1))(1)
        # a univariate over a multivariate (or another variable): Multivariate
        y = PF.polyvar(:y)
        s = (x + 1) // y
        @test s isa PF.RationalFunction{QQ,NN,Multivariate}
        @test s(:x => 1, :y => 2) == 1
        @test (x // PF.UnivariatePolynomial([0, 1], :t)) isa PF.RationalFunction{QQ,NN,Multivariate}
        @test_throws ArgumentError s(:x => 1)
        # symbolic exponents
        X = PF.sparse_polyvar(:x; exponents = Ar.Symbolic{ZZ})
        g = (X^Ar.Symbolic{ZZ}(:n) - 1) // (X - 1)
        @test g isa PF.RationalFunction{QQ,Ar.Symbolic{ZZ},Univariate}
        @test sprint(show, g) == "(x^n - 1) // (x - 1)"
        g4 = Ar.substitute(g, :n => 4)
        @test g4(2) == 15 && g4(3 // 1) == 40
        @test PF.coefficient_domain(g) === QQ && PF.exponent_domain(g) === Ar.Symbolic{ZZ}
    end

    @testset "simplify with symbolic exponents (the powers lifted to new variables)" begin
        x = PF.sparse_polyvar(:x; exponents = Ar.Symbolic{ZZ})
        y = PF.sparse_polyvar(:y; exponents = Ar.Symbolic{ZZ})
        n, m = Ar.Symbolic{ZZ}(:n), Ar.Symbolic{ZZ}(:m)
        @test PF.simplify((x^Ar.Symbolic{ZZ}(:(n + 2)) - x^n) // (x^2 - 1)) == x^n
        @test PF.simplify((x^Ar.Symbolic{ZZ}(:(2n)) - 1) // (x^n - 1)) == x^n + 1
        @test PF.simplify((x^Ar.Symbolic{ZZ}(:(3n)) - 1) // (x^n - 1)) == x^Ar.Symbolic{ZZ}(:(2n)) + x^n + 1
        s = PF.simplify((x^Ar.Symbolic{ZZ}(:(2n)) - y^Ar.Symbolic{ZZ}(:(2n))) // (x^n - y^n))
        @test s == x^n + y^n && PF.variables_kind(s) === Multivariate
        # a common monomial (the shift of the exponents)
        t = PF.simplify((x^Ar.Symbolic{ZZ}(:(n + 1)) * y^m) // (x^n * y^Ar.Symbolic{ZZ}(:(m + 2))))
        @test numerator(t) == x && denominator(t) == y^2
        # a result with a symbolic number of terms is not found: unchanged
        u = (x^n - y^n) // (x - y)
        @test PF.simplify(u) === u
        # the sum of three rational functions: (x - 1) cancels, for all values of n and m
        r = x^n // (x - 1) + (-1) // (x - 1) + x^m // (x + 1)
        sr = PF.simplify(r)
        @test denominator(sr) == x^2 - 1
        for (nv, mv) in ((3, 2), (5, 1), (0, 4)), v in (2 // 1, 3 // 1, -5 // 2)
            vals = Dict(:n => nv, :m => mv)
            @test Ar.substitute(r, vals)(v) == Ar.substitute(sr, vals)(v)
        end
        # Laurent polynomials
        L = PF.sparse_polyvar(:z; exponents = ZZ)
        @test PF.simplify((L - L^-1) // (L^2 - 1)) == 1 // L
        # polynomial (non-affine) exponents: nothing to cancel, the same rational function
        w = x^Ar.Symbolic{ZZ}(:(n * m)) // x
        @test PF.simplify(w) == w
        # a symbolic coefficient other than a power of an integer: unchanged
        z = PF.sparse_polyvar(:z; coefficients = Ar.Symbolic{alcyon.Algebra.QQ}, exponents = Ar.Symbolic{ZZ})
        wz = (Ar.Symbolic{alcyon.Algebra.QQ}(:a) * z) // z
        @test PF.simplify(wz) === wz
    end
end
