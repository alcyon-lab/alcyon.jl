# Alcyon

```@meta
CurrentModule = alcyon
```

Alcyon — the CAS for **A**lgebra, geometr**Y**, **C**ombinatorics, **O**ptimization and
**N**umber theory — is a computational system written in Julia. Although it does not reinvent
the wheel (Nemo, AbstractAlgebra, Polyhedra.jl and CDDLib are its backends), it is not bound by
decisions made decades ago: it makes a fresh start, with its own types for the mathematical
objects it works with.

Alcyon brings together work by several contributors and several repositories that were merged
into one package in 2026 (see [How this repository was merged](developer-guide/merge.md)); who
wrote what is recorded on the [Credits](developer-guide/credits.md) page and in the header of
every source file.

## This documentation

- **User guide.** [Getting started](user-guide/getting-started.md): installing and loading
  alcyon, a first session. [Modules](user-guide/modules.md): what each module of alcyon is,
  with a link to its page. [Deprecated aliases](user-guide/deprecated.md): the old module
  names and what to use instead.
- **Modules.** One page per module (for example [Geometry](Geometry/index.md) or
  [Root isolation](Algebra/Polynomials/RootIsolation/index.md)): what it is, how to use it,
  examples, credits and its API (the docstrings). The pages mirror the module tree: the page of
  `alcyon.A.B` is `docs/src/A/B/index.md`.
- **Developer guide.** [Contributing](developer-guide/contributing.md) (the layout of the
  repository and the conventions of the code), [Testing](developer-guide/testing.md),
  [Documentation and citations](developer-guide/documentation.md), the
  [Credits](developer-guide/credits.md), [How this repository was merged](developer-guide/merge.md)
  and the [ToDo](developer-guide/todo.md) list.
- **References.** The papers that the functions of alcyon implement, cited by their authors
  inside the code: [Citations by function](citations.md) and the [References](references.md).

## A first look

```julia
using alcyon
G = alcyon.Geometry
sq = G.Polytope([[0, 0], [1, 0], [0, 1], [1, 1]])
G.f_vector(sq)                                           # [4, 4]
G.count_lattice_points(sq)                               # 4
x = alcyon.Algebra.Polynomials.polyvar(:x)
alcyon.Algebra.Polynomials.RootIsolation.descartes(x^2 - 2)   # two isolating intervals
```

See [Getting started](user-guide/getting-started.md) for the installation.
