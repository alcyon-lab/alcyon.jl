# PTOPO.jl

Julia port of **PTOPO** (Maple) by **Christina Katsamaki**,
https://github.com/zafeirakopoulos/PTOPO. PTOPO computes the topology of
rational parametric curves. Ported on 2026-11-20.

## Where the code is (alcyon)

- `packages/Geometry/curves.jl` (`alcyon.Geometry`): the curve concept, `Curve`,
  `parametrization`, `is_there_point_at_infinity`, `is_proper`, `make_proper`, `mgcd`,
  `get_phi`, `get_assoc`, `example`.
- `packages/Geometry/ptopo.jl` (module `alcyon.Geometry.PTOPO`): the topology algorithm; it
  re-exports the curve names, so `using alcyon.Geometry.PTOPO` gives the whole API.
- `packages/Geometry/test/ptopo.jl`: the tests.

(Consolidation step 3, 2026: split by concept from `packages/Geometry/PTOPO/src/PTOPO.jl`.)
Originally the port depended on SLV.jl, the port of the SLV library that PTOPO uses for real
algebraic numbers; since consolidation step 2 it uses alcyon's polynomials
(`alcyon.Algebra.Polynomials`), real algebraic numbers (`alcyon.Arithmetic.RootOf`) and
solvers (`alcyon.Algebra.Polynomials.RootIsolation`). The only other dependency is `Printf`
(stdlib). There is no plotting dependency.

## Usage

```julia
using alcyon, alcyon.Geometry.PTOPO, alcyon.Algebra.Polynomials.SLV
t = polyvar(:t)
c = parametrization([t^2 - 1, t^3 - t], [1, 1])   # nodal cubic, phi = p ./ q
topology(c)
point_summary(c)          # prints isolated points, poles, extreme, boundary, cusps, double points
c.Dt, c.Ct, c.Et          # parameters (alcyon.Arithmetic.RootOf) of double points, cusps, extreme points
double_points(c)          # [(parameter, exact coordinates at the interval midpoint), ...]
g = draw(c)               # (points = [(coords, label)], segments = [(p, q)])
draw_svg(c, "node.svg")   # optional minimal SVG drawing
```

The README example is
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
  `BigFloat`).
- **Topology:** `topology` (parameter sequences split at poles, with the
  first/last merge) and `draw`. `draw` builds the same points and segments as the
  Maple procedure, but returns them as data instead of a plot.
- Printing (`poles`, `point_at_infinity`, `extreme_points`, `boundary_points`,
  `cusps`, `double_points`, `isolated_points`, `point_summary`), `get_phi`,
  `get_assoc`, `get_box`, and `example(n)`.

## Not ported / differences

- **State:** the Maple module keeps global state. Here it lives in a `Curve`
  object that is passed to every function.
- **Plane curves only.** The topology (`compute_points`/`topology`) raises an
  error for space curves. The Maple file also handles only the 2D case
  (`compute_intersections_with_box_2`, `h[1], h[2]`). The 3D features in the
  README (random projection, apparent singularities) are not in `ptopo.mpl`.
  `parametrization`, `is_proper` and `make_proper` work for n = 3.
- **Plotting:** `draw` returns data, and `draw_svg` writes a simple SVG with the
  Maple colours. There are no Maple `plots`/`plottools` equivalents.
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

`packages/Geometry/test/ptopo.jl` checks:
- nodal cubic: node at (0,0) from t = ±1, extreme points, box, boundary points
- cusp `(t^2, t^3)`
- isolated point of `y^2 = x^2(x-1)`
- folium of Descartes: pole, reparametrization, node and extreme points
  `(2^(2/3), 2^(1/3))`, `(2^(1/3), 2^(2/3))`
- an improper parametrization made proper
- the README curve
- SVG output, and the 3D limitation
- that the curve names of `alcyon.Geometry` and `alcyon.Geometry.PTOPO` are the same objects
