# Curves

```@meta
CurrentModule = alcyon.Geometry.Curves
```

`alcyon.Geometry.Curves` (`src/Geometry/Curves/`) holds the curves of alcyon: rational
parametric curves and their topology (the PTOPO port), and a placeholder for implicit curves.

| File | Contents |
|---|---|
| `parametric_curves.jl` | rational parametric curves `t -> (p_i(t)/q_i(t))_i`: [`Curve`](@ref) (= `ParametricCurve`), [`parametrization`](@ref), [`is_there_point_at_infinity`](@ref), [`is_proper`](@ref), [`make_proper`](@ref), [`get_phi`](@ref), [`get_assoc`](@ref), [`point_at`](@ref) (the point φ(t): exact at a rational `t`, approximate at a `RootOf`; formerly the private `_phi_at`, public since the concept-placement pass), [`curve_example`](@ref) (= `Curves.example`); the topology of plane curves (PTOPO): [`compute_points`](@ref), [`topology`](@ref), [`poles`](@ref), [`point_at_infinity`](@ref), [`cusps`](@ref), [`double_points`](@ref), [`extreme_points`](@ref), [`isolated_points`](@ref), [`boundary_points`](@ref), [`point_summary`](@ref), [`get_box`](@ref) |
| `implicit_curves.jl` | implicit curves (placeholder): [`ImplicitCurve`](@ref) (defining polynomials and variables); [`implicitize`](@ref) (not implemented yet). To be populated with implicit plane/space curves, implicitization of parametric curves and conversion between the implicit and parametric forms |
| `test/Geometry/Curves/runtests.jl` | the tests (run by `test/Geometry/runtests.jl`) |

The drawing of the topology graph (`draw`, the graph as data; `draw_svg`, an SVG file) was
`drawing.jl` here until consolidation step 5; it is [`alcyon.Visualization`](../../Visualization/index.md)
now (`src/Visualization/curves.jl`, `svg.jl`; `using alcyon.Visualization: draw, draw_svg`).

`alcyon.Geometry` re-exports `Curve`, `ParametricCurve`, `parametrization`, `is_proper`,
`make_proper`, `is_there_point_at_infinity`, `get_phi`, `get_assoc`, `ImplicitCurve` (the names
of its step-3 `curves.jl`). `alcyon.Geometry.PTOPO` is a deprecated alias module that re-exports
the old PTOPO API (including `Box2D`, `example`, `mgcd`). `mgcd`, `content(p, v)` and
`normalize`, written for the port, are in [`alcyon.Algebra.Polynomials`](../../Algebra/Polynomials/index.md) since
consolidation step 4; since the reorganization by concept also the port's helpers that are not
about curves: the lowest terms of a fraction (`normalize_fraction`, was `_reduce`), the
reparametrization substitution (`mobius_substitution`, was `_homsubs`), the numerical complex
roots (`complex_roots`, was `_complex_roots`), and in `alcyon.Arithmetic` the sort of real
algebraic numbers (`sort_algebraic`, was `_sortalg`).

## PTOPO: parametric curve topology

Julia port of **PTOPO** (Maple) by **Christina Katsamaki**,
https://github.com/zafeirakopoulos/PTOPO. PTOPO computes the topology of rational parametric
curves: the algorithm is described in [DBLP:journals/jsc/KatsamakiRTZ23](@cite) and
[DBLP:conf/issac/KatsamakiRTZ20](@cite), the Maple package in
[DBLP:journals/cca/KatsamakiRTZ20](@cite); the proper reparametrization is the algorithm of
Pérez-Díaz [DBLP:journals/cagd/Perez-Diaz06](@cite). Ported on 2026-11-20.

History of the files: the port was `packages/Geometry/PTOPO/src/PTOPO.jl` (module
`alcyon.Geometry.PTOPO`); consolidation step 3 split it into `packages/Geometry/curves.jl` (the
curve code, in `alcyon.Geometry`) and `packages/Geometry/ptopo.jl` (the topology);
consolidation step 4 made the nested module `alcyon.Geometry.Curves`: `ptopo.jl` became
`ParametricCurves.jl` (git mv; `parametric_curves.jl` since the lowercase renaming of 2026)
with `curves.jl` merged in, and the drawing went to
`drawing.jl` (since step 5 `src/Visualization/curves.jl`). The tests were
`packages/Geometry/PTOPO/test/runtests.jl`, then `packages/Geometry/test/ptopo.jl`, now
`test/Geometry/Curves/runtests.jl`.

Originally the port depended on SLV.jl, the port of the SLV library that PTOPO uses for real
algebraic numbers; since consolidation step 2 it uses alcyon's polynomials
(`alcyon.Algebra.Polynomials`), real algebraic numbers (`alcyon.Arithmetic.RootOf`) and
solvers (`alcyon.Algebra.Polynomials.RootIsolation`). The only other dependency is `Printf`
(stdlib). There is no plotting dependency.

## Usage

```julia
using alcyon, alcyon.Geometry.Curves, alcyon.Algebra.Polynomials.SLV
using alcyon.Visualization: draw, draw_svg
t = polyvar(:t)
c = parametrization([t^2 - 1, t^3 - t], [1, 1])   # nodal cubic, phi = p ./ q
topology(c)
point_summary(c)          # prints isolated points, poles, extreme, boundary, cusps, double points
c.Dt, c.Ct, c.Et          # parameters (alcyon.Arithmetic.RootOf) of double points, cusps, extreme points
double_points(c)          # [(parameter, exact coordinates at the interval midpoint), ...]
g = draw(c)               # a Drawing: points = [(coords, label)], segments = [(p, q)]  (alcyon.Visualization)
draw_svg(c, "node.svg")   # optional minimal SVG drawing
```

The README example of the Maple package is
`parametrization([(t^2+1)^2, 1], [(t^4+1)^2, t^6])`. The port goes through the
same steps: reparametrization for the point at infinity, the improper
parametrization made proper, then reparametrization again.

## What was ported

- **Initialization:** `parametrization`, `is_there_point_at_infinity`, random
  reparametrization `t -> (t0 t + 1)/(t - t0)` (`t0` can be fixed with a
  keyword), the associated polynomials `h_i(s,t)`, `is_proper`, and
  `make_proper` (Pérez-Díaz algorithm).
- **Points of interest:** poles, point at infinity, cusps and double/multiple
  points (via `SLV.solve_h_2`, with the same index bookkeeping
  `idxSt/idxSPt/idxDt/idxCt`), extreme points, bounding box, intersections with
  the box, and isolated points (numerical, as in Maple, which uses
  `fsolve(..., complex)`; here the roots come from an Aberth iteration in 256-bit
  `BigFloat`, `alcyon.Algebra.Polynomials.complex_roots`).
- **Topology:** `topology` (parameter sequences split at poles, with the
  first/last merge) and `draw`. `draw` builds the same points and segments as the
  Maple procedure, but returns them as data instead of a plot.
- Printing (`poles`, `point_at_infinity`, `extreme_points`, `boundary_points`,
  `cusps`, `double_points`, `isolated_points`, `point_summary`), `get_phi`,
  `get_assoc`, `get_box`, and `example(n)` (exported as `curve_example`).

## Not ported / differences

- **State:** the Maple module keeps global state. Here it lives in a `Curve`
  object that is passed to every function.
- **Plane curves only.** The topology (`compute_points`/`topology`) raises an
  error for space curves. The Maple file also handles only the 2D case
  (`compute_intersections_with_box_2`, `h[1], h[2]`). The 3D features in the
  README (random projection, apparent singularities) are not in `ptopo.mpl`.
  `parametrization`, `is_proper` and `make_proper` work for n = 3.
- **Plotting:** `draw` returns data (a `Drawing` of `alcyon.Visualization`), and `draw_svg`
  writes a simple SVG with the Maple colours; `visualize` opens a GLMakie figure when GLMakie
  is loaded. There are no Maple `plots`/`plottools` equivalents.
- `compute_topology` is exported in Maple but never defined, so it is not ported.
- Multivariate gcd (Maple `gcd`) was implemented for the port as `mgcd`, using a
  primitive PRS; since consolidation step 4 `mgcd` (now the backend gcd, normalized) and its
  helpers `content(p, v)`, `normalize` are in `alcyon.Algebra.Polynomials`.
- `ListTools:-Categorize` with the non-transitive "share a parameter" relation
  is implemented as connected components.
- Bounding box: if there are no poles, extreme points or singular points, the
  box defaults to `[-1,1]^2`, where Maple would fail on `min([])`. Sample points
  where a denominator vanishes are skipped.
- Isolated points are found numerically, as in the original: a non-real root
  `t` of `Res_s(h1,h2)` whose image has imaginary parts below `1e-10`. They are
  not certified.
- The labels in `other` ("p", "e", "b", "c", "d", ...) and the point colours
  follow the Maple code.

## Tests

`test/Geometry/Curves/runtests.jl` checks:
- nodal cubic: node at (0,0) from t = ±1, extreme points, box, boundary points
- cusp `(t^2, t^3)`
- isolated point of `y^2 = x^2(x-1)`
- folium of Descartes: pole, reparametrization, node and extreme points
  `(2^(2/3), 2^(1/3))`, `(2^(1/3), 2^(2/3))`
- an improper parametrization made proper
- the README curve
- SVG output, and the 3D limitation
- that the curve names of `alcyon.Geometry`, `alcyon.Geometry.Curves` and the alias
  `alcyon.Geometry.PTOPO` are the same objects, and that the alias re-exports the old API
- `ImplicitCurve` construction, and that `implicitize` throws its not-implemented error

## Credits

- **Christina Katsamaki**: PTOPO (Maple), https://github.com/zafeirakopoulos/PTOPO: the
  algorithms and examples of `parametric_curves.jl` and of the drawing
  (`src/Visualization/curves.jl`).
- Julia port (2026-11-20) for alcyon; moved onto alcyon's polynomial and algebraic-number types
  in consolidation step 2; reorganized in steps 3 and 4 (see above).
- `implicit_curves.jl`: a skeleton of consolidation step 4.

## API

```@docs
Main.alcyon.Geometry.Curves
```

```@autodocs
Modules = [Main.alcyon.Geometry.Curves]
Filter = t -> !(t isa Module)
```
