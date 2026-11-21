# Visualization

```@meta
CurrentModule = alcyon.Visualization
```

`alcyon.Visualization` (`src/Visualization/`) holds all visualization facilities of
alcyon. It is loaded after [`alcyon.Geometry`](../Geometry/index.md), whose objects it draws. Created in
consolidation step 5 (2026) on the request that every visualization facility (curves,
polyhedra, ...) live in one module.

Design: a **backend-agnostic core** (plain Julia, no plotting dependency) that turns every
drawable object into drawing data, plus **heavy backends as package extensions**.

| File / folder | Contents |
|---|---|
| `drawing.jl` | [`Drawing`](@ref) (points with labels, segments, polygons / faces in `Float64`, a viewport `box`, `title`, `style`, `source`), [`point_style`](@ref) (the colour and marker of a point label, for every backend), `merge` / `+`, [`bounds`](@ref), [`drawing_data`](@ref), [`visualize`](@ref), the backend registry ([`register_backend!`](@ref), [`backends`](@ref)), the hooks [`makie_plot!`](@ref) / [`makie_figure`](@ref) of the GLMakie backend |
| `curves.jl` | [`draw`](@ref)`(c::Curve; NN)`: the topology graph of a plane parametric curve (PTOPO), `drawing_data(::Curve)` |
| `polyhedra.jl` | `drawing_data` of points (`Vector`, `Point`, `Vertex`, lists), `Ray`s (to `apex + direction`, or to the boundary of a `box`), `PolyhedralCone`s (clipped to a `box`, default `apex ± 1`: polygon / faces, the rays as segments, the apex `"a"`), `Polytope`s and `Polyhedron`s (vertices `"v"`, edges, the polygon in the plane / the facets in space as polygons in cyclic order; unbounded ones clipped to a `box`), `PolyhedralFan`s (each cone clipped to the `box`, default `[-1, 1]^n`, labelled `"cone i"`), lists of drawables |
| `minkowski_decomposition.jl` | [`DecompositionDrawing`](@ref) (polytope, summands, sum), [`decomposition_drawing`](@ref)`(P)`, `decomposition_drawing(A, b[, lib]; ignoreScaling)`, `decomposition_drawing(summands)`; the deprecated forwarding method `alcyon.Geometry.VisualizeDecomposition(A, b)` |
| `svg.jl` | [`svg`](@ref)`(d)` (the SVG document of a plane drawing; a `DecompositionDrawing` side by side), [`draw_svg`](@ref)`(x, filename; kw...)` |
| `scripts/Visualization/minkowski_decomposition_gui.jl` | İsmail Tapan's interactive GUI of the Minkowski decomposition (GLMakie, LRSLib, GLPK; standalone) |
| `test/Visualization/runtests.jl` | tests of the drawing data (e.g. the unit square gives 4 segments, a 2D fan gives its cones clipped to the box, the cube 6 faces), of the SVG output (well-formed, expected numbers of elements), of the backend registry and of the API consistency of the GLMakie extension |
| `ext/AlcyonGLMakieExt.jl` | the GLMakie backend, see below |

## API

```julia
using alcyon, alcyon.Visualization
G = alcyon.Geometry
sq = G.Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
d = drawing_data(sq)              # Drawing in R^2 (4 points, 4 segments, 1 polygons)
d.points, d.segments, d.polygons  # (coords, label), (p, q), (vertices in cyclic order, label)
svg(d)                            # the SVG document as a String
draw_svg(sq, "square.svg")        # written to a file
draw_svg(G.normal_fan(sq), "fan.svg"; box = 2)        # the 4 quadrants clipped to [-2, 2]^2
drawing_data(G.PolyhedralCone([[1, 0], [1, 1]], [0, 0]); box = ([-1, -1], [4, 2]))
drawing_data(G.Polytope([[x, y, z] for x in 0:1, y in 0:1, z in 0:1][:]))   # 8 vertices, 12 edges, 6 faces
t = alcyon.Algebra.Polynomials.polyvar(:t)
c = G.parametrization([t^2 - 1, t^3 - t], [1, 1])     # a plane curve
draw(c)                           # its topology graph (PTOPO): points labelled b/o/e/i/c/d, segments
draw_svg(c, "curve.svg"; NN = 3)  # the "minimal drawing" of the PTOPO port, Maple colours
dd = decomposition_drawing(G.Polytope([[0, 0], [1, 0], [2, 1], [2, 2], [1, 2], [0, 1]]))
dd.polytope, dd.summands, dd.sum  # Drawings; svg(dd) lays them side by side
visualize(sq)                     # without a backend: the Drawing; with `using GLMakie`: a figure
visualize(dd)                     # the figure of VisualizeDecomposition (GLMakie)
```

`visualize(x; backend = :glmakie)` names the backend; `backends()` lists the registered ones.
Plane drawings only for SVG; 3D drawings need the GLMakie backend. Everything is in `Float64`
(exact objects are converted after the geometry is computed exactly).

## The GLMakie extension

`ext/AlcyonGLMakieExt.jl` is a package extension of alcyon, loaded when GLMakie is loaded next
to alcyon (`using alcyon, GLMakie`; GLMakie is not a dependency of alcyon). It registers itself
as the `:glmakie` backend, so that `visualize(x)` opens an interactive 2D / 3D figure of any
drawable object (curves, points, rays, cones, polytopes, polyhedra, fans, Minkowski
decompositions) instead of returning the drawing data. The methods it defines:

| Method | What it does |
|---|---|
| `Visualization.makie_plot!(ax, d::Drawing; color)` | a `Drawing` into an `Axis` / `Axis3` |
| `Visualization.makie_figure(d::Drawing)` | a figure with one axis |
| `Visualization.makie_figure(dd::DecompositionDrawing)` | the figure of MinkowskiDecomposition's `VisualizeDecomposition`: the input polytope in the 3×3 block at the left, the summands in a grid of 3 rows, the sum of the summands at the right (`mesh!` of `Polyhedra.Mesh(polytope)` for polytopes with more than two vertices, `lines!` for segments, `scatter!` for points) |

The extension is not tested (GLMakie is not installed on the test machine); the tests parse it
and check that every name it imports from or qualifies with `alcyon.Visualization` /
`alcyon.Geometry` exists, and that it only adds methods to the hooks `makie_plot!`,
`makie_figure`. The interactive GUI script `scripts/Visualization/minkowski_decomposition_gui.jl` (İsmail
Tapan) uses this extension (it also needs LRSLib and GLPK).

## Credits

- **Christina Katsamaki**: PTOPO (Maple), https://github.com/zafeirakopoulos/PTOPO: `draw`
  (the topology graph, which the Julia port returns as data) and the colours of the minimal
  SVG drawing, via the Julia port (2026-11-20; `packages/Geometry/Curves/drawing.jl` until
  consolidation step 5, moved here with `git mv` as `curves.jl`; `draw_svg` generalized into
  `svg.jl`).
- **İsmail Tapan**: MinkowskiDecomposition (https://gitlab.com/ismltpn/minkowski-decomposition): `VisualizeDecomposition` (the
  data preparation in `minkowski_decomposition.jl`, the GLMakie figure in
  `ext/AlcyonGLMakieExt.jl`) and the GUI `scripts/Visualization/minkowski_decomposition_gui.jl` (was `gui.jl`,
  then `packages/Geometry/scripts/minkowski_decomposition_gui.jl`).
- Consolidation step 5 (2026): `Drawing`, the drawing data of points, rays, cones, polytopes,
  polyhedra and fans, the SVG writer, the backend registry, the tests.

## Reference

```@docs
Main.alcyon.Visualization
```

```@autodocs
Modules = [Main.alcyon.Visualization]
Filter = t -> !(t isa Module)
```
