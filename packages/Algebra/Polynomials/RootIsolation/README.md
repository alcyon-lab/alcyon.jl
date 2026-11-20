# Milne.jl

Julia port of **Milne** (Maple) by **Zafeirakis Zafeirakopoulos**,
https://github.com/zafeirakopoulos/milne. It isolates the real solutions of
bivariate polynomial systems using Milne's volume function. Ported on 2026-11-20.

It depends on [SLV.jl](../SLV) for exact polynomial arithmetic and the
Sylvester-Habicht sequence (developed by relative path, `[sources] SLV = {path = "../SLV"}`).

## Usage (the README example)

```julia
using Milne, SLV
x, y = polyvar(:x), polyvar(:y)
h1 = 2x^2 + 3x*y + y^2 - 3
h2 = 4x^2 + 7y^2 + 9y
boxes, times = solveMilne(h1, h2, 1)
# boxes == [[-2, -3//4, -5//4, 1//2], [-3//4, 1//2, -5//4, 1//2]]
```

Each `[a, b, c, d]` contains exactly one real solution in `[a,b] x [c,d]`.
`times` holds the timings for the volume function, initial box, PRS,
subdivision, and total. This is the output in the original README.
`solveMilne(h1, h2, 1; bound = :cauchy)` gives the older output from the same
README, `[[-5/4,-3/8,-5/4,-3/8], [-3/8,1/2,-5/4,-3/8]]`.

## What was ported

`solveMilne`, `computeVF`, `computeInitialBox`, `computePRS` (selector 1),
`subdiv2`, `per`, and the local `MaxBoundRoots`. The variables `u, t, s` that
Maple uses implicitly are generated internally, and renamed if they clash with
the input variables.

## Not ported / differences

- `computeVF_multires` is not ported. It uses Maple's `mbezout`. Calling it
  raises an error.
- `computePRS` selectors 2 and 3 are not ported. They call `PRS:-subresPRS` and
  `PRS:-primpartPRS`, which do not exist in the Maple `PRS` module, so they
  never worked. Calling them raises an error. The local `primpartPRS` was not
  ported either.
- `MaxBoundRoots` uses `[coeffs(p)][1]` in Maple, whose order is unspecified.
  The leading coefficient is the choice that reproduces the README exactly.
  With that choice the result is **not a root bound** in general. For example,
  for the system `x^2 + 2y^2 = 6, xy = 1` the initial box holds only 2 of the 4
  real solutions. The option `bound = :cauchy` uses the Cauchy bound and finds
  all of them. The default stays `:maple` to keep the port faithful.
- Like the original, the method assumes generic position. For example, for the
  symmetric system `x^2 + y^2 = 4, xy = 1` the last Sylvester-Habicht element
  vanishes on `t = s`, which is the diagonal through the corners of the initial
  box. The port then warns "FAIL! Last element was 0..." and returns `[]`, as
  the Maple code does.
- `subdiv2` has a `max_loops` safety limit (default 10^6). The Maple version
  has this limit commented out.
- The output is `(boxes, times)` instead of one flat Maple list.

## Tests

`test/runtests.jl` reproduces both README outputs exactly. For each box it
checks that exactly one real solution lies inside, and that the number of boxes
equals the number of real solutions. The solutions are found independently with
a Float64 branch-tracing and bisection solver (and also cross-checked with
`SLV.solve_2`). It also covers a four-solution system, the Maple-bound
limitation, the non-generic symmetric case, and `per`.
