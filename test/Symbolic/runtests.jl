# Tests of alcyon.Symbolic (src/Symbolic), added in consolidation step 1: the symbolic
# scalar Value (below) and, included at the end, one file per topic:
#   expressions.jl  src/Symbolic/expressions.jl (gizem's expression utilities)
#   piecewise.jl    src/Symbolic/piecewise.jl (piecewise structures, their constructors, the
#                   demo script scripts/Symbolic/piecewise_demo.jl)
# (until the concept-placement pass, 2026: gizem.jl and test/core/symbolics.jl)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon

const S = alcyon.Symbolic

# Some functions print while they work (gizem's getIndices); keep test output clean.
quietly(f) = redirect_stdout(f, devnull)

@testset "alcyon.Symbolic" begin
    @testset "module and alias" begin
        @test alcyon.Symbolics === alcyon.Symbolic        # old name kept as an alias
        @test alcyon.Value === S.Value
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
        # no Base method of these functions may mention Symbol/Expr while being defined in
        # alcyon.Symbolic
        for f in (+, -, *, /, //, isinteger, transpose)
            for m in methods(f)
                m.module === S || continue
                sig = Base.unwrap_unionall(m.sig)
                @test any(T -> T === S.Value, sig.parameters[2:end])
            end
        end
    end

    @testset "Value: construction" begin
        v = S.Value(3)
        @test v.val == 3 && isempty(v.free) && isempty(v.bound)
        a = S.Value(:a)
        @test a.val === :a && a.free == Set([:a])
        e = S.Value(:(a + 2b))
        @test e.free == Set([:a, :b])
        @test convert(S.Value, 5) == S.Value(5)
        @test convert(Number, S.Value(7)) === 7
        @test_throws ErrorException convert(Number, a)
        @test eltype(Vector{S.Value}([1, 2])) === S.Value
        @test zero(S.Value) == 0 && one(S.Value) == 1
        @test zeros(S.Value, 2) == [0, 0]
        @test isinteger(S.Value(4)) && !isinteger(S.Value(1 // 2)) && !isinteger(a)
        @test Integer(S.Value(4)) === 4
        @test S.issymbolic(a) && !S.issymbolic(v)
    end

    @testset "Value: arithmetic" begin
        a = S.Value(:a)
        @test (S.Value(2) + 3) == 5
        @test (S.Value(2) * S.Value(3)) == 6
        @test (S.Value(1) // 2) == 1 // 2
        @test -S.Value(2) == -2
        x = a + 1
        @test x isa S.Value && x.val == :(a + 1) && x.free == Set([:a])
        @test (2 * a).val == :(2 * a)
        @test (a - :b).free == Set([:a, :b])
        @test (a + S.Value(:b)).free == Set([:a, :b])   # union of both (upstream lost b's)
        @test (a + 0).val === :a                         # trivial cases folded
        @test (a * 1).val === :a
        @test (0 * a) == 0
        @test (-a).val == :(-a)
        # comparisons are numeric only
        @test S.Value(1) < S.Value(2) && S.Value(1) < 2 && 0 < S.Value(1)
        @test_throws ArgumentError a < 0
        # equality and hashing agree
        @test S.Value(2) == 2 && 2 == S.Value(2)
        @test hash(S.Value(2)) == hash(2)
        @test length(unique([S.Value(1), S.Value(1), S.Value(:a), S.Value(:a)])) == 2
        # broadcasting treats a Value as a scalar
        @test [1, 2] .* S.Value(3) == [3, 6]
    end

    @testset "substitute / evaluate" begin
        a = S.Value(:a)
        x = (a - 3) * 2
        y = S.substitute(x, :a => 5)
        @test y isa S.Value && isempty(y.free)
        @test S.evaluate(y) == 4
        @test S.evaluate(S.substitute(a // 2 + :b, Dict(:a => 1, :b => 2))) == 5 // 2
        @test S.substitute(:c, :a => 1) === :c         # upstream returned `nothing` here
        @test S.substitute(:(a + c), :a => 1) == :(1 + c)
        @test_throws ArgumentError S.evaluate(a)
        @test_throws ArgumentError S.evaluate(:(f(1)))
        # upstream, an Expr with a symbol head stands for a symbol
        @test S.symbols(Expr(:α)) == Set([:α])
        @test S.evaluate(S.substitute(S.Value(Expr(:α)) + 1, :α => 2)) == 3
    end

    @testset "affine_simplify (2026)" begin
        as = S.affine_simplify
        t = S.Value(:t)
        @test as(t - t) == S.Value(0) && !S.issymbolic(as(t - t))
        @test as(-(-t)) == t
        @test as(S.Value(:(s + 2t - 1))) == as(S.Value(:(2t - 1 + s)))
        @test as(S.Value(:(s + 2t - 1))).val == :(s + 2t + -1)
        @test as(-t).val == :(-t)
        @test as(S.Value(:(2k - 1)) // 2).val == Expr(:call, :+, :k, -1 // 2)
        @test as((t - 3) // -1 - (3 - t)) == S.Value(0)
        @test as(S.Value(:(t * t))) == S.Value(:(t * t))       # not affine: unchanged
        @test as(S.Value(:(t // s))) == S.Value(:(t // s))
        @test as(S.Value(3 // 2)) == S.Value(3 // 2)
        # the same value as before, for any values of the symbols
        for v in (S.Value(:(s + 2t - 1)), (t - 3) // 2 * 4 - t, S.Value(:(-(s - t) + 1 // 3)))
            for (a, b) in ((0, 0), (2, -5), (-1, 7))
                subs = Dict(:s => a, :t => b)
                @test S.evaluate(S.substitute(as(v), subs)) == S.evaluate(S.substitute(v, subs))
            end
        end
    end

    @testset "affine_form (2026)" begin
        af = S.affine_form
        @test af(S.Value(:(2s - t + 1 // 2))) == (Dict(:s => 2, :t => -1), 1 // 2)
        @test af(S.Value(:t) - S.Value(:t)) == (Dict{Symbol,Rational{BigInt}}(), 0)
        @test af(:t) == (Dict(:t => 1), 0) && af(3) == (Dict{Symbol,Rational{BigInt}}(), 3)
        @test af(S.Value(:(t * s))) === nothing
    end

    @testset "CaseValue <-> Value" begin
        cv = S.createCaseValue(:(i + j), [:m])
        v = S.Value(cv)
        @test v.val == :(i + j) && v.free == Set([:i, :j]) && v.bound == Set([:m])
        cv2 = S.CaseValue(v)
        @test cv2.expr == cv.expr && cv2.free_variables == [:i, :j] && cv2.bound_constants == [:m]
        @test S.Constraint(:(i <= 3)).symbols == [:<=, :i]
    end
end

include("expressions.jl")
include("piecewise.jl")
