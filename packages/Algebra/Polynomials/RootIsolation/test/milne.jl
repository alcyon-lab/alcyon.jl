# Tests for the Julia port of Milne (Maple) by Zafeirakis Zafeirakopoulos,
# https://github.com/zafeirakopoulos/milne.
# Moved here in consolidation step 2 (2026) from packages/Algebra/Polynomials/Milne/test/runtests.jl
# (git mv). Milne is now milne.jl of alcyon.Algebra.Polynomials.RootIsolation; the tests use the
# alias module alcyon.Algebra.Polynomials.Milne.
using Test
# alcyon integration: test the in-tree subpackage through the alcyon module path
using alcyon
using alcyon.Algebra.Polynomials.Milne
using alcyon.Algebra.Polynomials.SLV

const x = polyvar(:x)
const y = polyvar(:y)

inbox(b, p) = b[1] <= p[1] <= b[2] && b[3] <= p[2] <= b[4]

# Independent numerical solver (Float64, no SLV): `ybranches(x)` gives the real
# y-values on the curve h1 = 0 above x; scan x for sign changes of h2 along
# each branch and bisect.
function numeric_solutions(ybranches, h2f; xr = (-20.0, 20.0), N = 200_000)
    sols = Tuple{Float64,Float64}[]
    for k in 1:2
        g(xv) = (ys = ybranches(xv); ys === nothing ? NaN : h2f(xv, ys[k]))
        xs = range(xr[1], xr[2]; length = N)
        for i in 1:N-1
            a, b = xs[i], xs[i+1]
            ga, gb = g(a), g(b)
            (isnan(ga) || isnan(gb)) && continue
            if ga == 0
                push!(sols, (a, ybranches(a)[k])); continue
            end
            ga * gb < 0 || continue
            for _ in 1:100
                m = (a + b) / 2
                g(m) * ga > 0 ? (a = m) : (b = m)
            end
            push!(sols, (a, ybranches(a)[k]))
        end
    end
    sols
end

@testset "Milne" begin

@testset "per" begin
    # permanences: (1,2), (-1,-3), and (0,2) since 0*2 >= 0; (-3,0) never counts
    @test per([1, 2, -1, -3, 0, 2]) == 3
    @test per(Int[]) == 0
    @test per([1]) == 0
    @test per([-1, -1, -1]) == 2
end

@testset "README example" begin
    h1 = 2x^2 + 3x * y + y^2 - 3
    h2 = 4x^2 + 7y^2 + 9y
    boxes, times = solveMilne(h1, h2, 1)
    # exact output of the README (current Maple version)
    @test boxes == [[-2, -3 // 4, -5 // 4, 1 // 2], [-3 // 4, 1 // 2, -5 // 4, 1 // 2]]
    @test length(times) == 5 && all(>=(0), times)
    @test computeInitialBox(h1, h2) == [-2, 3, -3, 4]

    # independent numerical solving: h1 = 0  <=>  y = (-3x ± sqrt(x^2 + 12)) / 2
    yb(xv) = ((-3xv - sqrt(xv^2 + 12)) / 2, (-3xv + sqrt(xv^2 + 12)) / 2)
    h2f(xv, yv) = 4xv^2 + 7yv^2 + 9yv
    sols = numeric_solutions(yb, h2f)
    @test length(sols) == 2
    @test length(boxes) == length(sols)
    for b in boxes
        @test count(p -> inbox(b, p), sols) == 1
    end
    # agreement with exact solving by SLV
    @test length(solve_2([h1, h2])) == length(boxes)

    # the older README output is obtained with a genuine (Cauchy) root bound
    boxes2, _ = solveMilne(h1, h2, 1; bound = :cauchy)
    @test boxes2 == [[-5 // 4, -3 // 8, -5 // 4, -3 // 8], [-3 // 8, 1 // 2, -5 // 4, -3 // 8]]
    for b in boxes2
        @test count(p -> inbox(b, p), sols) == 1
    end
end

@testset "ellipse and hyperbola" begin
    # x^2 + 2y^2 = 6, x y = 1: x^4 - 6x^2 + 2 = 0, x^2 = 3 ± sqrt(7), y = 1/x
    h1 = x^2 + 2y^2 - 6
    h2 = x * y - 1
    sols = Tuple{Float64,Float64}[]
    for s1 in (-1, 1), s2 in (-1, 1)
        xv = s1 * sqrt(3 + s2 * sqrt(7.0))
        push!(sols, (xv, 1 / xv))
    end
    boxes, _ = solveMilne(h1, h2, 1; bound = :cauchy)
    @test length(boxes) == 4
    for b in boxes
        @test count(p -> inbox(b, p), sols) == 1
    end
    # With the Maple bound (lcoeff/coefficient, not a root bound, see README) the
    # initial box is too small: only the solutions inside it are found.
    bb = computeInitialBox(h1, h2)
    boxes_m, _ = solveMilne(h1, h2, 1)
    @test all(b -> count(p -> inbox(b, p), sols) == 1, boxes_m)
    @test length(boxes_m) == count(p -> inbox(bb, p), sols) == 2
end

@testset "symmetric system: non-generic position" begin
    # x^2 + y^2 = 4, x y = 1 is symmetric under x <-> y; the last element of the
    # Sylvester-Habicht sequence vanishes on t = s, i.e. at the corners of the
    # (square) initial box.  The Maple code prints "FAIL! Last element was 0..."
    # and returns []; the port does the same.
    boxes, _ = @test_logs (:warn, r"FAIL") solveMilne(x^2 + y^2 - 4, x * y - 1, 1; bound = :cauchy)
    @test isempty(boxes)
end

@testset "not ported" begin
    @test_throws ErrorException computeVF_multires(x, y)
    S0, S1 = computeVF(x - 1, y - 2)
    @test_throws ErrorException computePRS(S0, S1, 2)
end

end
