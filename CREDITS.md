# Credits

Alcyon brings together work by several contributors. This file lists who wrote what.
When you add or merge code, add an entry here.

## Project

- **Alcyon** — Zafeirakis Zafeirakopoulos (creator, maintainer)

## Components

### Alcyon core: `src/`, `doc/`, `makeDocs.jl`, `Project.toml`

Merged with full history from the `dev` branch of https://gitlab.com/alcyon-lab/alcyon.jl
(upstream commit `3ec5e13`, 2023-02-15). To see who changed what, run `git log` or
`git blame` on any file.

- **Zafeirakis Zafeirakopoulos**: package definition (2021), Geometry (`Point`, `Line`),
  and Polyhedra (`Vertex`, `Ray`, `Cone`, `Fan`, `Polyhedron`, `Polytope`), 2021.
- **Sena Erdoğan**: Documenter.jl documentation (`doc/`, `makeDocs.jl`), docstrings,
  contributor guidelines page (2022–2023). Sena's commit `c74b82c` ("added missing files
  and folders", 2022-02-22) is also where the AI, Algebra, Combinatorics, Linear Algebra,
  Optimization and Symbolics modules first appear in the history. The commit message
  suggests these files may have been brought in from elsewhere, so their original author
  is not certain from git alone.
- Generated `doc/assets/` files come from Documenter.jl (MIT License).

### Unmerged upstream branches (kept as `alcyon-lab/*` remote-tracking branches)

These branches of https://gitlab.com/alcyon-lab/alcyon.jl were imported with their history
but are not merged into the main code yet:

| Branch | Author(s) | Content |
|---|---|---|
| `RootIsolation` | h sabri (git name) | Real root isolation (Vincent / Sturm), continued-fraction algebraic numbers, datasets and benchmarks, 2021–2023 |
| `citation-project` | Abdullah Küsgülü | `Citation` module: citation parser, dblp lookup, bibfile generation, CLI, 2021–2023 |
| `ComputationGraphs` | Haktan Bilgehan Dilber | Computation graphs, 2023 |
| `minkDecomp` | XLVII-47 (git name; email mucahitucer) | Earlier Minkowski decomposition and chamber complex implementation, 2022 |
| `ML-optimal-method` | jin Hussein | ML-based optimal method selection, 2022 |
| `gizem` | gizemsungu (git name) | Types, index sets, expression utilities, 2021 |
| `PO`, `devtools` | Zafeirakis Zafeirakopoulos | Restructuring into `packages/`, a `PO` module and package-creation tooling, 2023 |
| `master` | Zafeirakis Zafeirakopoulos | Old release branch (2021) |
| `documenter` | Sena Erdoğan | Already merged into `dev` |

### MinkowskiDecomposition — `modules/MinkowskiDecomposition/`

- **Author:** İsmail Tapan
- **Supervisor:** Dr. Zafeirakis Zafeirakopoulos
- **Context:** Graduation project (Bitirme Projesi), Gebze Technical University, 2022–2023
- **Upstream:** https://gitlab.com/ismltpn/minkowski-decomposition
  (merged at upstream commit `d618c76`, 2023-03-08)
- **License:** GPL-3.0
- **What it contains:** computation of all Minkowski decompositions of an integral
  polytope given as `Ax ≤ b` (`CalculateSummands`), chamber complex computation
  (`ChamberComplex`), visualization (`VisualizeDecomposition`), a GUI (`gui.jl`),
  benchmarks, tests, documentation, the project report and presentations.
- The full upstream commit history was kept in this repository through `git subtree`.
  To see it, run `git log fd40658^2` (the upstream side of the merge commit `fd40658`).

#### Third-party material inside this component

- `report/src/` — Gebze Technical University thesis LaTeX template,
  © 2021 U. I. I. Derbashi, MIT License (see `report/src/LICENSE`).
- `presentations/*/src/gtu-presentation.sty` — GTU beamer presentation style from
  [zafeirakopoulos/gtu-presentation](https://github.com/zafeirakopoulos/gtu-presentation), GPL-3.0.
