# Tests of alcyon.Visualization (src/Visualization): drawing data of curves, points,
# rays, cones, polytopes, polyhedra, fans and Minkowski decompositions; the SVG writer; the
# backend registry; the API consistency of the GLMakie extension (GLMakie is not installed on
# the test machine, so the extension is only parsed and checked against the names it uses).
# Consolidation step 5 (2026). The curve-topology tests themselves are in
# test/Geometry/Curves/runtests.jl.
# Authors of the tested code: Zafeirakis Zafeirakopoulos (consolidation step 5), Christina
# Katsamaki (PTOPO's drawing) and İsmail Tapan (VisualizeDecomposition); tests written for alcyon (2026) by Zafeirakis Zafeirakopoulos.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test
using alcyon
using alcyon.Visualization
using alcyon.Geometry: Polytope, Polyhedron, PolyhedralCone, PolyhedralFan, Ray, Point, Vertex,
    normal_fan, vertices
using alcyon.Geometry.Curves: parametrization, topology
using alcyon.Algebra.Polynomials: polyvar

const V = alcyon.Visualization
const t = polyvar(:t)

count_tag(s, tag) = length(collect(eachmatch(Regex("<" * tag * "\\b"), s)))
hasseg(d, p, q) = (p, q) in d.segments || (q, p) in d.segments      # either orientation
canon(s) = s[1] <= s[2] ? s : (s[2], s[1])
segset(d) = Set(canon.(d.segments))
# a well-formed SVG document: one root, every element closed, balanced angle brackets
function wellformed_svg(s)
    startswith(s, "<svg ") && endswith(s, "</svg>\n") || return false
    count(==('<'), s) == count(==('>'), s) || return false
    opened = count_tag(s, "svg") + count_tag(s, "title")
    closed = length(collect(eachmatch(r"</(svg|title)>", s)))
    selfclosed = length(collect(eachmatch(r"/>", s)))
    leaves = sum(count_tag(s, tag) for tag in ("rect", "line", "circle", "polygon"))
    return opened == closed && selfclosed == leaves
end

@testset "Visualization" begin

@testset "Drawing" begin
    d = Drawing(2; points = [([0, 0], "v"), ([1, 1//2], "e")], segments = [([0, 0], [1, 1//2])],
                polygons = [([[0, 0], [1, 0], [0, 1]], "t")], title = "test")
    @test d.dim == 2 && length(d.points) == 2 && d.points[2] == ([1.0, 0.5], "e")
    @test d.segments == [([0.0, 0.0], [1.0, 0.5])]
    @test d.polygons[1][1] == [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]] && d.polygons[1][2] == "t"
    @test !isempty(d) && isempty(Drawing(3))
    @test occursin("2 points, 1 segments, 1 polygons", sprint(show, d))
    @test_throws ArgumentError Drawing(4)
    @test_throws DimensionMismatch Drawing(2; points = [([0, 0, 0], "v")])
    lo, hi = bounds(d)                        # bounding box with a 5 % margin
    @test lo ≈ [-0.05, -0.05] && hi ≈ [1.05, 1.05]
    @test bounds(Drawing(2; points = [([1, 1], "v")]); margin = 0) == ([0.5, 0.5], [1.5, 1.5])   # degenerate
    @test bounds(Drawing(2; box = ([-2, -2], [2, 2]))) == ([-2.0, -2.0], [2.0, 2.0])
    e = merge(d, Drawing(2; points = [([5, 5], "v")], box = ([0, 0], [6, 6])))
    @test length(e.points) == 3 && e.box == ([0.0, 0.0], [6.0, 6.0]) && (d + d).segments == vcat(d.segments, d.segments)
    @test_throws DimensionMismatch merge(d, Drawing(3))
    @test drawing_data(d) === d
end

@testset "points and rays" begin
    @test drawing_data([1, 2]).points == [([1.0, 2.0], "v")]
    @test drawing_data(Point([1, 2, 3])).dim == 3 && drawing_data(Vertex([1, 2])).points == [([1.0, 2.0], "v")]
    @test length(drawing_data([[0, 0], [1, 0], [0, 1]]).points) == 3
    r = drawing_data(Ray([1, 2]))
    @test r.points == [([0.0, 0.0], "a")] && r.segments == [([0.0, 0.0], [1.0, 2.0])]
    rb = drawing_data(Ray([1, 2]); box = 1)
    @test rb.segments == [([0.0, 0.0], [0.5, 1.0])]               # to the boundary of [-1,1]^2
    @test drawing_data(Ray([1, 0], [2, 0]); box = 1).segments == []  # apex outside the box
    @test length(drawing_data([Ray([1, 0]), Ray([0, 1])]).segments) == 2
end

@testset "polytopes: the unit square gives 4 segments" begin
    sq = Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
    d = drawing_data(sq)
    @test d.dim == 2 && length(d.points) == 4 && all(p -> p[2] == "v", d.points)
    @test length(d.segments) == 4
    @test length(d.polygons) == 1 && length(d.polygons[1][1]) == 4
    # the polygon is in cyclic order: consecutive vertices differ in exactly one coordinate
    P = d.polygons[1][1]
    @test all(count(!=(0), P[i] .- P[mod1(i + 1, 4)]) == 1 for i in 1:4)
    @test d.source === sq && d.title == "polytope"
    # edges are segments between vertices
    @test all(s -> s[1] in first.(d.points) && s[2] in first.(d.points), d.segments)
    # lower-dimensional polytopes
    @test drawing_data(Polytope([[0, 0], [2, 1]])).segments == [([0.0, 0.0], [2.0, 1.0])]
    @test isempty(drawing_data(Polytope([[1, 1]])).segments) && length(drawing_data(Polytope([[1, 1]])).points) == 1
    # a hexagon
    hexagon = Polytope([[0, 0], [1, 0], [2, 1], [2, 2], [1, 2], [0, 1]])
    @test length(drawing_data(hexagon).segments) == 6 && length(drawing_data(hexagon).polygons[1][1]) == 6
    # H-representation input, floating point
    @test length(drawing_data(Polytope([1.0 0; -1 0; 0 1; 0 -1], [1.0, 0, 1, 0])).segments) == 4
    @test_throws ArgumentError drawing_data(Polytope([[0, 0, 0, 0], [1, 0, 0, 0]]))
end

@testset "polytopes in space: the cube gives 6 faces and 12 edges" begin
    cube = Polytope([[x, y, z] for x in 0:1, y in 0:1, z in 0:1][:])
    d = drawing_data(cube)
    @test d.dim == 3 && length(d.points) == 8 && length(d.segments) == 12 && length(d.polygons) == 6
    @test all(f -> length(f[1]) == 4, d.polygons)
    # each face is a planar cycle: consecutive vertices at distance 1
    for (F, _) in d.polygons
        @test all(sum(abs.(F[i] .- F[mod1(i + 1, 4)])) == 1 for i in 1:4)
    end
    tet = Polytope([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    @test length(drawing_data(tet).polygons) == 4 && length(drawing_data(tet).segments) == 6
    @test_throws ArgumentError svg(d)                     # SVG is for plane drawings
end

@testset "unbounded polyhedra are clipped" begin
    quadrant = Polyhedron([[0, 0]]; rays = [[1, 0], [0, 1]])
    d = drawing_data(quadrant)                            # default box: vertices ± 1
    @test length(d.polygons) == 1 && length(d.polygons[1][1]) == 4
    @test [0.0, 0.0] in first.(d.points) && [1.0, 1.0] in first.(d.points)
    d2 = drawing_data(quadrant; box = 3)
    @test [3.0, 3.0] in first.(d2.points)
    @test occursin("clipped", d.title)
end

@testset "cones clipped to a box" begin
    c = PolyhedralCone([[1, 0], [1, 1]], [0, 0])
    d = drawing_data(c)                                   # default box: apex ± 1
    @test d.dim == 2 && d.box == ([-1.0, -1.0], [1.0, 1.0])
    @test d.points[1] == ([0.0, 0.0], "a")
    @test length(d.polygons) == 1 && length(d.polygons[1][1]) == 3    # the triangle (0,0),(1,0),(1,1)
    @test length(d.segments) == 3                         # the rays coincide with two edges
    @test hasseg(d, [0.0, 0.0], [1.0, 0.0]) && hasseg(d, [0.0, 0.0], [1.0, 1.0])
    d2 = drawing_data(c; box = 2)
    @test hasseg(d2, [0.0, 0.0], [2.0, 2.0])
    d3 = drawing_data(c; box = ([-1, -1], [4, 2]))        # the ray (1,1) leaves at y = 2
    @test hasseg(d3, [0.0, 0.0], [2.0, 2.0]) && hasseg(d3, [0.0, 0.0], [4.0, 0.0])
    @test_throws ArgumentError drawing_data(c; box = ([0, 0], [0, 1]))
    # a cone in space, with an apex
    c3 = PolyhedralCone([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [1, 1, 1])
    @test drawing_data(c3).dim == 3 && length(drawing_data(c3).polygons) == 6   # the clipped cube
    @test drawing_data(c3).points[1] == ([1.0, 1.0, 1.0], "a")
    # the trivial cone is its apex
    @test drawing_data(PolyhedralCone(Vector{Int}[], [0, 0])).points == [([0.0, 0.0], "a")]
end

@testset "a 2D fan gives its cones clipped to the box" begin
    sq = Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
    F = normal_fan(sq)                                    # the 4 quadrants
    d = drawing_data(F)
    @test d.dim == 2 && d.box == ([-1.0, -1.0], [1.0, 1.0])
    @test length(d.polygons) == 4
    @test Set(last.(d.polygons)) == Set(["cone 1", "cone 2", "cone 3", "cone 4"])
    @test all(f -> length(f[1]) == 4, d.polygons)        # each quadrant clipped to a square
    @test ([0.0, 0.0], "a") in d.points
    # the 4 rays as segments from the apex to the boundary of the box
    for q in ([1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0])
        @test hasseg(d, [0.0, 0.0], q)
    end
    @test length(unique(d.segments)) == length(d.segments) == 12   # 4 squares, 16 edges, 4 shared
    d2 = drawing_data(F; box = 2)
    @test hasseg(d2, [0.0, 0.0], [2.0, 0.0]) && all(v -> all(abs.(v) .<= 2), first.(d2.points))
    @test drawing_data(PolyhedralFan()).dim == 2 && isempty(drawing_data(PolyhedralFan()))
    F3 = normal_fan(Polytope([[x, y, z] for x in 0:1, y in 0:1, z in 0:1][:]))
    @test drawing_data(F3).dim == 3 && length(drawing_data(F3).polygons) == 8 * 6
end

@testset "point labels: one table for all backends (point_style)" begin
    # concept-placement pass (2026): was POINT_COLORS of svg.jl and a copy in the GLMakie extension
    for l in ("v", "o", "b", "a")
        @test V.point_style(l) == ("black", :circle)
    end
    @test V.point_style("e") == ("khaki", :circle) && V.point_style("r") == ("blue", :circle)
    @test V.point_style("i") == ("red", :circle)
    for l in ("c", "d", "cd", "unknown")
        @test V.point_style(l) == ("red", :rect)
    end
    d = V.Drawing(2; points = [([0, 0], "e"), ([1, 1], "cd"), ([1, 0], "r")])
    s = svg(d)
    @test occursin("r=\"3\" fill=\"khaki\"", s) && occursin("r=\"3\" fill=\"blue\"", s)
    @test occursin("height=\"7\" fill=\"red\"", s) && count_tag(s, "rect") == 2   # frame + box
    # the GLMakie extension reads the same table
    ext = read(joinpath(pkgdir(alcyon), "ext", "AlcyonGLMakieExt.jl"), String)
    @test occursin("Visualization.point_style(label)", ext) && !occursin(":khaki", ext)
end

@testset "SVG output" begin
    sq = Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
    s = svg(sq)
    @test wellformed_svg(s)
    @test count_tag(s, "polygon") == 1 && count_tag(s, "line") == 4 && count_tag(s, "circle") == 4
    @test occursin("<title>polytope</title>", s)
    @test count_tag(s, "rect") == 1                      # the frame
    F = normal_fan(sq)
    sf = svg(F; size = 200)
    @test wellformed_svg(sf) && count_tag(sf, "polygon") == 4 && occursin("""width="200.000" height="200.000\"""", sf)
    # a curve: green segments, black points, red boxes for the double point
    c = parametrization([t^2 - 1, t^3 - t], [1, 1]; verbose = false)
    sc = svg(draw(c))
    @test wellformed_svg(sc) && count_tag(sc, "line") == length(draw(c).segments)
    @test occursin("stroke=\"green\"", sc) && count_tag(sc, "rect") >= 2   # frame + double point boxes
    @test count_tag(sc, "circle") + (count_tag(sc, "rect") - 1) == length(draw(c).points)
    # draw_svg writes the file; keywords go to drawing_data
    mktempdir() do dir
        f = joinpath(dir, "square.svg")
        @test draw_svg(sq, f; size = 300) == f
        @test wellformed_svg(read(f, String)) && occursin("""width="300.000\"""", read(f, String))
        g = draw_svg(F, joinpath(dir, "fan.svg"); box = 2)
        @test count_tag(read(g, String), "polygon") == 4
        h = draw_svg(c, joinpath(dir, "curve.svg"); NN = 3)
        @test count_tag(read(h, String), "line") == length(draw(c; NN = 3).segments)
    end
    @test_throws ArgumentError svg(drawing_data(Polytope([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])))
end

@testset "curves: draw" begin
    c = parametrization([t^2 - 1, t^3 - t], [1, 1]; verbose = false)
    g = draw(c)
    @test g isa Drawing && g.dim == 2 && !isempty(g.segments)
    @test g.box == ([-2.0, -2.0], [1.0, 2.0])             # the bounding box of PTOPO
    @test count(p -> occursin("d", p[2]), g.points) >= 2
    @test g.style[:segment_color] == "green" && g.source === c
    @test drawing_data(c; NN = 3) == draw(c; NN = 3)
    @test length(draw(c; NN = 4).points) > length(draw(c; NN = 1).points)
    # draw(p, q) builds and draws the curve
    @test draw([t^2, t^3], [1, 1]; verbose = false) isa Drawing
end

@testset "Minkowski decompositions" begin
    hexagon = Polytope([[0, 0], [1, 0], [2, 1], [2, 2], [1, 2], [0, 1]])
    dd = decomposition_drawing(hexagon)
    @test dd isa DecompositionDrawing
    @test length(dd) == length(alcyon.Geometry.CalculateSummands(hexagon))
    @test dd.polytope.dim == 2 && length(dd.polytope.segments) == 6
    # the three segment summands (the hexagon is their sum), the rest are points / dilates
    @test count(d -> length(d.segments) == 1 && isempty(d.polygons), dd.summands) == 3
    # the sum is the hexagon again (the vertex order may differ)
    @test segset(dd.sum) == segset(dd.polytope) && Set(dd.sum.points) == Set(dd.polytope.points)
    @test dd.sum.title == "sum of the summands"
    @test occursin("$(length(dd)) summands", sprint(show, dd))
    @test [d.title for d in dd.summands] == ["summand $i" for i in 1:length(dd)]
    ind = decomposition_drawing(hexagon; ignoreScaling = true)     # 3 segments, 2 triangles, points
    @test length(ind) >= 5
    # from (A, b), the VisualizeDecomposition signature: the unit square = 2 segments
    sq = decomposition_drawing([1 0; -1 0; 0 1; 0 -1], [1, 0, 1, 0])
    @test length(sq) == 2 && length(sq.polytope.polygons) == 1
    # from the summands
    s2 = decomposition_drawing([Polytope([[0, 0], [1, 0]]), Polytope([[0, 0], [0, 1]])])
    @test length(s2) == 2 && length(s2.sum.segments) == 4
    @test_throws ArgumentError decomposition_drawing(Polytope{Rational{BigInt}}[])
    # the merged drawing, SVG side by side, visualize without a backend
    m = drawing_data(dd)
    @test m isa Drawing && length(m.segments) == 6 + sum(length(d.segments) for d in dd.summands) + 6
    s = svg(dd)
    @test wellformed_svg(s)
    @test count_tag(s, "rect") == 2 + length(dd)          # one frame per cell, no point boxes
    @test count_tag(s, "polygon") == 2 + count(d -> !isempty(d.polygons), dd.summands)
    @test visualize(dd) === dd
    mktempdir() do dir
        f = draw_svg(dd, joinpath(dir, "hexagon.svg"))
        @test count_tag(read(f, String), "rect") == 2 + length(dd)
    end
    # the two segments of the unit square, side by side: 4 frames, 2 polygons (square and sum)
    s2svg = svg(sq)
    @test count_tag(s2svg, "rect") == 4 && count_tag(s2svg, "polygon") == 2
end

@testset "visualize and the backend registry" begin
    sq = Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
    @test isempty(backends())
    @test visualize(sq) == drawing_data(sq)                        # no backend: the data
    @test visualize(drawing_data(sq)) == drawing_data(sq)
    @test_throws ArgumentError visualize(sq; backend = :glmakie)
    calls = []
    register_backend!(:test, d -> (push!(calls, d); :figure))
    try
        @test backends() == [:test]
        @test visualize(sq) === :figure && calls[1] == drawing_data(sq)
        @test visualize(decomposition_drawing(sq)) === :figure && calls[2] isa DecompositionDrawing
        @test visualize(sq; backend = :test) === :figure
    finally
        delete!(V.BACKENDS, :test)
    end
    @test isempty(backends())
end

@testset "GLMakie extension: parses, and only uses names that exist" begin
    @test Base.get_extension(alcyon, :AlcyonGLMakieExt) === nothing     # GLMakie is not installed
    src = read(joinpath(pkgdir(alcyon), "ext", "AlcyonGLMakieExt.jl"), String)
    haserror(ex) = ex isa Expr && (ex.head in (:error, :incomplete) || any(haserror, ex.args))
    ast = Meta.parseall(src)
    @test !haserror(ast)
    @test any(ex -> Meta.isexpr(ex, :module) && ex.args[2] === :AlcyonGLMakieExt, ast.args)
    # every `using alcyon.X: a, b` / `import alcyon.X: a` of the extension names existing things,
    # and every qualified `Visualization.f` / `Geometry.f` in its body exists
    for m in eachmatch(r"(?:using|import)\s+alcyon\.([A-Za-z.]+):\s*([^\n]+(?:\n[ \t]+[^\n]+)*)", src)
        mod = foldl((M, s) -> getfield(M, Symbol(s)), split(m.captures[1], '.'); init = alcyon)
        imported = join([replace(l, r"#.*" => "") for l in split(m.captures[2], '\n')], " ")
        names_ = [Symbol(strip(n)) for n in split(imported, ',') if !isempty(strip(n))]
        for n in names_
            @test isdefined(mod, n) || (@info "extension imports an unknown name" mod n; false)
        end
    end
    for m in eachmatch(r"\b(Visualization|Geometry)\.([A-Za-z_!]+)", src)
        mod = getfield(alcyon, Symbol(m.captures[1]))
        n = Symbol(m.captures[2])
        @test isdefined(mod, n) || (@info "extension uses an unknown name" mod n; false)
    end
    @test occursin("register_backend!(:glmakie", src)
    # the methods the extension adds exist as functions here (it extends, never defines)
    for f in ("makie_plot!", "makie_figure")
        @test occursin("Visualization." * f, src)
        @test isdefined(V, Symbol(f))
    end
    @test isempty(methods(V.makie_plot!)) && isempty(methods(V.makie_figure))
    # the GUI script calls alcyon.Visualization
    gui = read(joinpath(pkgdir(alcyon), "scripts", "Visualization", "minkowski_decomposition_gui.jl"), String)
    @test !haserror(Meta.parseall(gui))
    @test occursin("alcyon.Visualization", gui) && occursin("decomposition_drawing", gui)
end

end
