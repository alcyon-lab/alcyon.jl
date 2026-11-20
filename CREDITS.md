# Credits

Alcyon brings together work by several contributors. This file lists who wrote what.
When you add or merge code, add an entry here.

## Project

- **Alcyon** — Zafeirakis Zafeirakopoulos (creator, maintainer)

## Components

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
