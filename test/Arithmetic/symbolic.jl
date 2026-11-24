# Tests of the symbolic values of alcyon.Arithmetic (src/Arithmetic/symbolic.jl): Symbolic{D},
# İsmail Tapan's `Value` of his Polyhedral Omega implementation merged with the domain tag
# Symbolic{D} in 2026. Until then the tests of alcyon.Symbolic's Value (test/Symbolic/runtests.jl,
# added in consolidation step 1, moved here with git mv when that module was dissolved; its
# expression and piecewise tests are test/Arithmetic/expressions.jl and
# test/LinearAlgebra/piecewise.jl). The tests use Symbolic{QQ}, the entries of the cones of
# Polyhedral Omega.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

const S = alcyon.Arithmetic
const L = alcyon.Functions   # the piecewise structures
const QQ, ZZ = alcyon.Algebra.QQ, alcyon.Algebra.ZZ
const V = S.Symbolic{QQ}

@testset "alcyon.Arithmetic: Symbolic{D}" begin
    @testset "the type, and the removed module" begin
        @test alcyon.Symbolic === S.Symbolic            # the name of the dissolved module, 2026
        @test !(alcyon.Symbolic isa Module) && !isdefined(alcyon, :Symbolics) && !isdefined(alcyon, :Value)
        @test V <: S.Symbolic && S.Symbolic{ZZ} !== V
        # changing the domain keeps the value
        z = S.Symbolic{ZZ}(:t)
        @test V(z) isa V && V(z).val === :t && V(z).free == Set([:t])
        @test sprint(show, V(:t)) == "Symbolic{QQ}(:t)"
        # within one domain only
        @test_throws MethodError z + V(1)
    end

    @testset "the two subtypes: AffineSymbolic, SymbolicExpression (2026)" begin
        A, E = S.AffineSymbolic{QQ}, S.SymbolicExpression{QQ}
        @test isabstracttype(S.Symbolic) && A <: S.Symbolic{QQ} && E <: S.Symbolic{QQ}
        t, u = V(:t), V(:u)
        @test t isa A && V(3) isa A && V(:(2t - u + 1 // 2)) isa A && V(3 // 2) isa A
        @test V(:(t * u)) isa E && V(:(t^2)) isa E && V(2.5) isa E
        # exact affine arithmetic stays affine, canonical (sorted symbols, no zero terms)
        a = 2t - u + 3
        @test a isa A && a.coefficients == [:t => 2, :u => -1] && a.constant == 3
        @test a.val == Expr(:call, :+, :(2t), :(-u), 3) && a.free == Set([:t, :u]) && isempty(a.bound)
        @test (a - 2t) == 3 - u && (a // 2) isa A && (a // 2).constant == 3 // 2
        @test t - t == 0 && !S.issymbolic(t - t) && (t - t) isa A
        @test (t * 3) isa A && (t * u) isa E && (t // u) isa E && ((t * u) // u) isa E
        @test hash(2t + 1) == hash(V(:(1 + 2t))) && 2t + 1 == V(:(1 + 2t))
        @test S.substitute(a, :u => 1) == 2t + 2 && S.substitute(a, :u => 1) isa A
        @test S.evaluate(S.substitute(a, Dict(:t => 1, :u => 4))) == 1
        # conversions
        @test S.AffineSymbolic{QQ}(:(3t - 1)) == 3t - 1
        @test_throws ArgumentError S.AffineSymbolic{QQ}(:(t * t))
        @test convert(S.AffineSymbolic{QQ}, 2) == 2
        @test S.Symbolic{ZZ}(t) isa S.AffineSymbolic{ZZ}
        # bound symbols (piecewise case values) keep the expression form
        @test V(:(t + 1), Set([:t]), Set([:m])) isa E
    end

    @testset "no type piracy on Base.Expr / Base.Symbol" begin
        # the upstream Polyhedral Omega implementation defined these on Base types; they must not
        # exist any more
        @test !hasmethod(+, Tuple{Symbol,Symbol})
        @test !hasmethod(+, Tuple{Expr,Int})
        @test !hasmethod(*, Tuple{Int,Symbol})
        @test !hasmethod(-, Tuple{Expr})
        @test !hasmethod(//, Tuple{Expr,Int})
        @test_throws MethodError :a + :b
        @test_throws MethodError :(a + 1) * 2
        @test !hasmethod(isinteger, Tuple{Symbol})
        @test !hasmethod(transpose, Tuple{Symbol})
        # a Base method of these functions defined in alcyon.Arithmetic that takes a Symbol or an
        # Expr must also take a symbolic value
        for f in (+, -, *, /, //, isinteger, transpose)
            for m in methods(f)
                m.module === S || continue
                ps = Base.unwrap_unionall(m.sig).parameters[2:end]
                any(T -> T isa Type && T !== Any && (Symbol <: T || Expr <: T), ps) || continue
                @test any(T -> T isa Type && T <: S.Symbolic, ps)
            end
        end
    end

    @testset "construction" begin
        v = V(3)
        @test v.val == 3 && isempty(v.free) && isempty(v.bound)
        a = V(:a)
        @test a.val === :a && a.free == Set([:a])
        e = V(:(a + 2b))
        @test e.free == Set([:a, :b])
        @test convert(V, 5) == V(5)
        @test convert(Number, V(7)) === 7
        @test_throws ArgumentError convert(Number, a)
        @test eltype(Vector{V}([1, 2])) === V
        @test zero(V) == 0 && one(V) == 1
        @test zeros(V, 2) == [0, 0]
        @test isinteger(V(4)) && !isinteger(V(1 // 2)) && !isinteger(a)
        @test Integer(V(4)) === 4
        @test S.issymbolic(a) && !S.issymbolic(v)
    end

    @testset "arithmetic" begin
        a = V(:a)
        @test (V(2) + 3) == 5
        @test (V(2) * V(3)) == 6
        @test (V(1) // 2) == 1 // 2
        @test -V(2) == -2
        x = a + 1
        @test x isa V && x.val == :(a + 1) && x.free == Set([:a])
        @test (2 * a).val == :(2 * a)
        @test (a - :b).free == Set([:a, :b])
        @test (a + V(:b)).free == Set([:a, :b])   # union of both (upstream lost b's)
        @test (a + 0).val === :a                         # trivial cases folded
        @test (a * 1).val === :a
        @test (0 * a) == 0
        @test (-a).val == :(-a)
        # comparisons are numeric only
        @test V(1) < V(2) && V(1) < 2 && 0 < V(1)
        @test_throws ArgumentError a < 0
        # equality and hashing agree
        @test V(2) == 2 && 2 == V(2)
        @test hash(V(2)) == hash(2)
        @test length(unique([V(1), V(1), V(:a), V(:a)])) == 2
        # broadcasting treats a Value as a scalar
        @test [1, 2] .* V(3) == [3, 6]
    end

    @testset "substitute / evaluate" begin
        a = V(:a)
        x = (a - 3) * 2
        y = S.substitute(x, :a => 5)
        @test y isa V && isempty(y.free)
        @test S.evaluate(y) == 4
        @test S.evaluate(S.substitute(a // 2 + :b, Dict(:a => 1, :b => 2))) == 5 // 2
        @test S.substitute(:c, :a => 1) === :c         # upstream returned `nothing` here
        @test S.substitute(:(a + c), :a => 1) == :(1 + c)
        @test_throws ArgumentError S.evaluate(a)
        @test_throws ArgumentError S.evaluate(:(f(1)))
        # upstream, an Expr with a symbol head stands for a symbol
        @test S.symbols(Expr(:α)) == Set([:α])
        @test S.evaluate(S.substitute(V(Expr(:α)) + 1, :α => 2)) == 3
    end

    @testset "affine_simplify (2026)" begin
        as = S.affine_simplify
        t = V(:t)
        @test as(t - t) == V(0) && !S.issymbolic(as(t - t))
        @test as(-(-t)) == t
        @test as(V(:(s + 2t - 1))) == as(V(:(2t - 1 + s)))
        @test as(V(:(s + 2t - 1))).val == :(s + 2t + -1)
        @test as(-t).val == :(-t)
        @test as(V(:(2k - 1)) // 2).val == Expr(:call, :+, :k, -1 // 2)
        @test as((t - 3) // -1 - (3 - t)) == V(0)
        @test as(V(:(t * t))) == V(:(t * t))       # not affine: unchanged
        @test as(V(:(t // s))) == V(:(t // s))
        @test as(V(3 // 2)) == V(3 // 2)
        # the same value as before, for any values of the symbols
        for v in (V(:(s + 2t - 1)), (t - 3) // 2 * 4 - t, V(:(-(s - t) + 1 // 3)))
            for (a, b) in ((0, 0), (2, -5), (-1, 7))
                subs = Dict(:s => a, :t => b)
                @test S.evaluate(S.substitute(as(v), subs)) == S.evaluate(S.substitute(v, subs))
            end
        end
    end

    @testset "affine_form (2026)" begin
        af = S.affine_form
        @test af(V(:(2s - t + 1 // 2))) == (Dict(:s => 2, :t => -1), 1 // 2)
        @test af(V(:t) - V(:t)) == (Dict{Symbol,Rational{BigInt}}(), 0)
        @test af(:t) == (Dict(:t => 1), 0) && af(3) == (Dict{Symbol,Rational{BigInt}}(), 3)
        @test af(V(:(t * s))) === nothing
    end

    @testset "CaseValue <-> Symbolic (the piecewise structures of alcyon.Functions)" begin
        cv = L.createCaseValue(:(i + j), [:m])
        v = V(cv)
        @test v.val == :(i + j) && v.free == Set([:i, :j]) && v.bound == Set([:m])
        cv2 = L.CaseValue(v)
        @test cv2.expr == cv.expr && cv2.free_variables == [:i, :j] && cv2.bound_constants == [:m]
        @test L.Constraint(:(i <= 3)).symbols == [:<=, :i]
    end
end
