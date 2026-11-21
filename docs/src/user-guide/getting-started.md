# Getting started

## Installing

Alcyon is not registered in the General registry. Clone the repository and instantiate its
environment (alcyon is developed and tested with Julia 1.12):

```sh
git clone <this repository> alcyon.jl
cd alcyon.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

To use it from another environment, add it by path instead:

```julia
using Pkg
Pkg.develop(path = "path/to/alcyon.jl")
```

The first `using alcyon` precompiles it and its dependencies (Nemo, AbstractAlgebra,
Polyhedra.jl, CDDLib, Symbolics.jl, Flux, ...), which takes a few minutes.

## Loading

```julia
using alcyon
```

While alcyon is being precompiled (the first `using alcyon`, or the first one after its code
changed), each module prints a line (`Using package Geometry.` and so on); loading the
precompiled package prints nothing. The modules are reached through `alcyon`: `alcyon.Geometry`, `alcyon.Algebra.Polynomials`, ... A short name
for a module you use often is a constant away:

```julia
G = alcyon.Geometry
P = alcyon.Algebra.Polynomials
```

## A first session

```julia
using alcyon
G = alcyon.Geometry

# a polytope from its vertices, its f-vector and its lattice points
sq = G.Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
G.f_vector(sq)                      # [4, 4]
G.count_lattice_points(sq)          # 4

# its Minkowski decomposition: polytopes whose sum is the square, and its indecomposable
# summands up to translation and dilation (two segments)
G.minkowski_decomposition(sq)
G.indecomposable_summands(sq)

# real roots of a polynomial, by Descartes' rule of signs
P = alcyon.Algebra.Polynomials
x = P.polyvar(:x)
P.RootIsolation.descartes(x^2 - 2)  # two isolating intervals
```

The [Modules](modules.md) page lists every module with a link to its page, where its
functions are documented with examples.

## Optional parts: package extensions

Heavy plotting and web dependencies are not dependencies of alcyon; they are package
extensions, loaded when you load the package next to alcyon:

- `using GLMakie` enables the interactive figures of [Visualization](../Visualization/index.md)
  (polytopes, cones, fans, Minkowski decompositions, curves);
- `using Genie` enables the web editor of [ComputationGraphs](../ComputationGraphs/index.md).

Without them, `alcyon.Visualization` still gives the drawing data and SVG output.

## Old names

Code written for earlier versions of alcyon may use module names that have changed; they still
work, as deprecated aliases. See [Deprecated aliases](deprecated.md) for the current names.

## Working on alcyon

The repository's own scripts (`test/jl.sh`, a memory-capped Julia used to run the tests, the
benchmarks and the documentation build; `test/check_all.sh`) are tools for developing alcyon,
not needed to use it: see the [Developer guide](../developer-guide/contributing.md).
