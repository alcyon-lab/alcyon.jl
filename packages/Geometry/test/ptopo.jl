# Tests for the Julia port of PTOPO (Maple) by Christina Katsamaki,
# https://github.com/zafeirakopoulos/PTOPO.
# Consolidation step 3: moved from packages/Geometry/PTOPO/test/runtests.jl (git mv); the curve
# code is in packages/Geometry/curves.jl (alcyon.Geometry), the topology in ptopo.jl
# (alcyon.Geometry.PTOPO, which re-exports the curve names); tests of that split at the end.
using Test
# alcyon integration: test the in-tree subpackage through the alcyon module path
using alcyon
using alcyon.Geometry.PTOPO
using alcyon.Algebra.Polynomials.SLV

const t = polyvar(:t)

# coordinates of the point with parameter r, after refining the isolating
# interval (exact evaluation at the midpoint, converted to Float64)
function coords(c, r)
    while r.J[2] - r.J[1] > big"1e-30"
        refine!(r, 10)
    end
    m = get_midpoint(r)
    [Float64(evaluate(c.NP[i], :t => m) / evaluate(c.DP[i], :t => m)) for i in 1:c.n]
end
param(r) = (while r.J[2] - r.J[1] > big"1e-30"; refine!(r, 10); end; Float64(get_midpoint(r)))
near(a, b; tol = 1e-9) = maximum(abs.(a .- b)) < tol
# multiset comparison of point lists up to tolerance
function sameset(A, B; tol = 1e-9)
    length(A) == length(B) || return false
    used = falses(length(B))
    for a in A
        k = findfirst(j -> !used[j] && near(a, B[j]; tol), eachindex(B))
        k === nothing && return false
        used[k] = true
    end
    true
end

@testset "PTOPO" begin

@testset "nodal cubic (t^2-1, t^3-t)" begin
    c = parametrization([t^2 - 1, t^3 - t], [1, 1]; verbose = false)
    @test is_proper(c)
    topology(c)
    @test isempty(c.Pt) && isempty(c.Ct) && isempty(c.IP_lst)
    # double point: the node (0,0), reached at t = -1 and t = 1
    @test sort(param.(c.Dt)) ≈ [-1.0, 1.0]
    @test all(r -> near(coords(c, r), [0, 0]), c.Dt)
    @test all(r -> occursin("d", r.other), c.Dt)
    # extreme points: x' = 2t = 0 at t = 0 -> (-1, 0); y' = 3t^2 - 1 = 0 at t = ±1/sqrt3
    a = 1 / sqrt(3)
    @test sameset([coords(c, e) for e in c.Et], [[-1.0, 0.0], [a^2 - 1, a^3 - a], [a^2 - 1, -(a^3 - a)]])
    @test sort(param.(c.Et)) ≈ [-a, 0, a]
    @test get_box(c) == Box2D(-2, 1, -2, 2)
    # the curve leaves the box twice, through the right side x = 1 (t = ±sqrt2)
    @test sort(param.(c.Bdt)) ≈ [-sqrt(2), sqrt(2)]
    @test length(c.Sq) == 1
    g = draw(c)
    @test !isempty(g.segments)
    @test count(p -> occursin("d", p[2]), g.points) >= 2
end

@testset "cusp (t^2, t^3)" begin
    c = parametrization([t^2, t^3], [1, 1]; verbose = false)
    topology(c)
    @test length(c.Ct) == 1 && isempty(c.Dt)
    @test param(c.Ct[1]) == 0.0 && is_rational(c.Ct[1])
    @test near(coords(c, c.Ct[1]), [0, 0])
    @test occursin("c", c.Ct[1].other)
    # the only stationary parameter (t = 0) is the cusp, so no extreme points
    @test isempty(c.Et)
    @test isempty(c.IP_lst)
end

@testset "isolated point (1+t^2, t+t^3): y^2 = x^2 (x-1)" begin
    c = parametrization([1 + t^2, t + t^3], [1, 1]; verbose = false)
    topology(c)
    @test isempty(c.Ct) && isempty(c.Dt)
    # the origin is reached for t = ±i only
    @test length(c.IP_lst) == 1 && near(c.IP_lst[1], [0.0, 0.0])
    # extreme point (1, 0) at t = 0 (x' = 2t); y' = 1 + 3t^2 has no real roots
    @test length(c.Et) == 1 && near(coords(c, c.Et[1]), [1.0, 0.0])
    @test any(p -> p[2] == "i", draw(c).points)
end

@testset "folium of Descartes (pole and point at infinity)" begin
    # x = 3t/(1+t^3), y = 3t^2/(1+t^3); the node at the origin comes from t = 0
    # and t = infinity, so PTOPO reparametrizes (t0 fixed for reproducibility)
    c = parametrization([3t, 3t^2], [1 + t^3, 1 + t^3]; t0 = 2, verbose = false)
    topology(c)
    @test length(c.Pt) == 1                      # the (reparametrized) pole t = -1
    @test isempty(c.Ct)
    @test length(c.Dt) == 2
    @test all(r -> near(coords(c, r), [0, 0]; tol = 1e-8), c.Dt)
    # extreme points (2^(2/3), 2^(1/3)) and (2^(1/3), 2^(2/3))
    @test sameset([coords(c, e) for e in c.Et], [[2^(2 / 3), 2^(1 / 3)], [2^(1 / 3), 2^(2 / 3)]]; tol = 1e-8)
    @test isempty(c.IP_lst)
    @test c.p_inf !== nothing                    # (degrees stay balanced after the Moebius map)
    @test length(c.Sq) >= 1
end

@testset "improper parametrization (t^2, t^4 + t^2)" begin
    c = parametrization([t^2, t^4 + t^2], [1, 1]; verbose = false)
    @test is_proper(c)
    phi = get_phi(c)
    # proper reparametrization Q(t) = (-t, t^2 - t), phi = Q(-t^2)
    @test phi[1][1] == -t && phi[1][2] == 1
    @test phi[2][1] == t^2 - t && phi[2][2] == 1
end

@testset "README example ((t^2+1)^2/(t^4+1)^2, 1/t^6)" begin
    c = parametrization([(t^2 + 1)^2, 1], [(t^4 + 1)^2, t^6]; t0 = 5, verbose = false)
    @test is_proper(c)
    topology(c)
    # A proper parametrization is u -> (((u+1)/(u^2+1))^2, u^-3) with u = t^2.
    # It has one real pole (u = 0) and a cusp at the origin (the image of
    # u = infinity, a finite parameter after the Moebius reparametrization).
    @test length(c.Pt) == 1
    @test length(c.Ct) == 1
    @test near(coords(c, c.Ct[1]), [0.0, 0.0])
    @test all(r -> !occursin("d", r.other), c.Ct)
    io = IOBuffer(); c.verbose = true; point_summary(c; io); c.verbose = false
    @test occursin("* Cusps:", String(take!(io)))
end

@testset "graph output" begin
    c = parametrization([t^2 - 1, t^3 - t], [1, 1]; verbose = false)
    f = joinpath(@__DIR__, "node_test_output.svg")
    try
        draw_svg(c, f)
        s = read(f, String)
        @test occursin("<svg", s) && occursin("<line", s)
    finally
        isfile(f) && rm(f)
    end
end

@testset "3D curves not ported" begin
    c = parametrization([t, t^2, t^3], [1, 1, 1]; verbose = false)
    @test c.n == 3 && is_proper(c)
    @test_throws ErrorException topology(c)
end

@testset "curves in alcyon.Geometry (consolidation step 3)" begin
    G = alcyon.Geometry
    @test PTOPO.Curve === G.Curve && PTOPO.parametrization === G.parametrization
    @test PTOPO.make_proper === G.make_proper && PTOPO.mgcd === G.mgcd
    @test PTOPO.is_proper === G.is_proper && PTOPO.example === G.example
    @test issubset([:Curve, :parametrization, :is_proper, :make_proper], names(G))
    c = G.parametrization([t^2 - 1, t^3 - t], [1, 1]; verbose = false)
    @test c isa G.Curve && G.is_proper(c) && G.get_phi(c) == [(t^2 - 1, MPoly(1)), (t^3 - t, MPoly(1))]
    # a non-proper parametrization (t -> t^2) is made proper on construction
    d = G.parametrization([t^2, t^4 + 1], [1, 1]; verbose = false)
    @test G.is_proper(d) && maximum(degree(f, :t) for (f, _) in G.get_phi(d)) == 2
end

end
