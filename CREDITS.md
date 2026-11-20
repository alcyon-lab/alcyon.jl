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
  and Polyhedra (`Vertex`, `Ray`, `Cone`, `Fan`, `Polyhedron`, `Polytope`), 2021. (The Algebra
  and LinearAlgebra modules are now in `packages/Algebra/` and `packages/LinearAlgebra/`; the
  Polyhedra types in `packages/Geometry/` (`polyhedra.jl`, `polytopes.jl`, `fans.jl`, and
  `compat.jl` for the alias module `alcyon.Polyhedra`, formerly `src/Polyhedra.jl`).)
- **Sena Erdoğan**: Documenter.jl documentation (`doc/`, `makeDocs.jl`), docstrings,
  contributor guidelines page (2022–2023). Sena's commit `c74b82c` ("added missing files
  and folders", 2022-02-22) is also where the AI, Algebra, Combinatorics, Linear Algebra,
  Optimization and Symbolics modules first appear in the history. The commit message
  suggests these files may have been brought in from elsewhere, so their original author
  is not certain from git alone.
- Generated `doc/assets/` files come from Documenter.jl (MIT License).

### Other alcyon-lab/alcyon.jl branches (merged with full history)

All branches of https://gitlab.com/alcyon-lab/alcyon.jl were merged into this branch with
their history. Their tips are also kept as local `alcyon-lab/*` branches.

| Branch | Author(s) | What it contributed | Where it is now |
|---|---|---|---|
| `RootIsolation` | h sabri (git name) | Real root isolation (Vincent, Sturm), continued-fraction algebraic numbers, datasets and benchmarks, 2021–2023 | since consolidation step 2: `packages/Algebra/Polynomials/RootIsolation/` (`sturm.jl`, `vincent.jl`, `polynomial_utility.jl`: identical to the standalone version, collapsed; `benchmarks/branch/`, `data_generators/branch/`; tests merged into `test/runtests.jl`) and `packages/Arithmetic/continued_fractions.jl` (`AlgebraicNumber.jl`); formerly `packages/Algebra/Polynomials/RootIsolationBranch/` (alias module `alcyon.Algebra.Polynomials.RootIsolationBranch`); results in `data/alcyon-lab-RootIsolation/` |
| `citation-project` | Abdullah Küsgülü (also as akusgulu) | `Citation` module: citation parser, dblp lookup, bibfile generation, CLI, 2021–2023 | `packages/Citation/` (subpackage `alcyon.Citation`) |
| `ComputationGraphs` | Haktan Bilgehan Dilber | Web-based computation graph editor (Genie), 2023 | `packages/ComputationGraphs/CompGraphEditor/` (subpackage `alcyon.ComputationGraphs.CompGraphEditor`; web server in `ext/AlcyonGenieExt.jl`) |
| `minkDecomp` | XLVII-47 (git name; email mucahitucer) | Earlier Minkowski decomposition and chamber complex implementation (Oscar), 2022 | since consolidation step 3: `packages/Geometry/alternatives/` (not loaded; README there; tests in `alternatives/test/`, environment `test/minkdecomp/`); formerly `src/MinkowskiDecomp/`, `src/ChamberComplex/` |
| `ML-optimal-method` | jin Hussein | ML-based optimal method selection (Flux), 2022 | `src/ml_optimal_method/` |
| `gizem` | Gizem Sungu (gizemsungu) | Types, index sets, expression utilities, 2021 | `src/{Init,Structures,Types,Util,Test}.jl` (reorganized into `packages/Symbolic/`) |
| `PO` | Zafeirakis Zafeirakopoulos | Restructuring into `packages/`, a Polyhedral Omega (`PO`) draft, 2023 | `packages/`, `alcyon.jl` |
| `devtools` | Zafeirakis Zafeirakopoulos | Package-creation tooling, 2023 | `devtools/` |
| `master` | Zafeirakis Zafeirakopoulos | Old release branch, 2021 (nothing beyond `dev`) | n/a |
| `documenter` | Sena Erdoğan | Already part of `dev` | see above |

### PO with Expr support: from https://github.com/zafeirakopoulos/poga

- **Author:** İsmail Tapan (branch `po-expr`, 2023: `EliminateLastCoordinate` with `Expr`
  support, `README-ismail.md`), on top of the `PO` branch above.
- **Where:** `packages/Geometry/src/`, `README-ismail.md`. The PO prototype files
  `packages/LinearAlgebra/PolyhedralOmega.jl` and `packages/LinearAlgebra/types.jl` were removed
  from the tree (they are kept in the history); see the POGA section below.
- `packages/SmithNormalForm/` is a vendored copy of **SmithNormalForm.jl** by Art
  (https://github.com/wildart/SmithNormalForm.jl), © 2017, MIT License.

### POGA: `packages/LinearAlgebra/PolyhedralOmega/` and `packages/LinearAlgebra/POGASymbolic/`

- **Author:** İsmail Tapan
- **Upstream:** https://github.com/ismltpn/POGA, MIT License
- `packages/LinearAlgebra/PolyhedralOmega/` (module `alcyon.LinearAlgebra.POGA`): `master` branch (Polyhedral Omega with AbstractAlgebra.jl, up to 2024-03-02).
  This PolyhedralOmega subpackage is İsmail Tapan's POGA, the finished version of the PO
  prototype (`packages/LinearAlgebra/PolyhedralOmega.jl` and `types.jl`: Zafeirakis
  Zafeirakopoulos 2023-05, İsmail Tapan 2023-10). The prototype was removed from the tree but is
  kept in the history (`git log -- packages/LinearAlgebra/PolyhedralOmega.jl`); its test cases are
  in `packages/LinearAlgebra/PolyhedralOmega/test/prototype_cases.jl`.
- `packages/LinearAlgebra/POGASymbolic/` (`alcyon.LinearAlgebra.POGASymbolic`): `symbolic.jl` branch (a Symbolics.jl variant). The two
  diverge, so they are kept side by side.

### RootIsolation: `packages/Algebra/Polynomials/RootIsolation/`, `packages/Arithmetic/` and `data/rootisolation/`

- **Author:** h sabri (git name, hsabri75)
- **Upstream:** https://github.com/hsabri75/rootisolation. Julia code was merged with its
  history (filtered to Julia files). The datasets and results (`.pol`, `.dat`, `.json`,
  `.txt`) were copied to `data/rootisolation/`.
- A newer, standalone version of the `RootIsolation` branch above (real root isolation
  thesis work: Vincent, Sturm, algebraic numbers, benchmarks against Oscar and MPSolve).
- Since consolidation step 2: `julia/src/{Sturm,Vincent,PolynomialUtility}` are
  `RootIsolation/{sturm,vincent,polynomial_utility}.jl`; `julia/src/AlgebraicNumbers/AlgebraicNumber.jl`
  (which did not load) is merged into `packages/Arithmetic/continued_fractions.jl`;
  `julia/benchmark/` is `RootIsolation/benchmarks/` and `data_generators/`; `julia/Test/` is
  `RootIsolation/test/upstream/` and `test/polynomial_utility.jl`; `graph/`, `mpsolve/` are in
  `RootIsolation/scripts/`; the number helpers are in `packages/Arithmetic/numbers.jl`.

### GFPolyhedraArithmetic: `packages/Combinatorics/`, `packages/Algebra/Polynomials/` and `data/GFPolyhedraArithmetic/`

- **Authors:** Betsani (git name; the email suggests Eugenia Betsani) and Zafeirakis Zafeirakopoulos, 2026
- **Upstream:** https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic,
  branches `main` and `Test`. Julia code was merged with its history (filtered to Julia
  files). The LattE inputs and `.rat` generating functions were copied to
  `data/GFPolyhedraArithmetic/`. The papers, slides and LaTeX were not merged (not Julia).
- Arithmetic of generating functions of polyhedra: Ben-Or–Tiwari / Berlekamp–Massey
  sparse interpolation, monomial counting, benchmarks against LattE.
- Formerly `packages/Geometry/GFPolyhedraArithmetic/` (`alcyon.Geometry.GFPolyhedraArithmetic`,
  now a deprecated alias module). Since consolidation step 4: `Code/Functions.jl` and
  `Code/MatrixBOT.jl` are `packages/Algebra/Polynomials/sparse_interpolation.jl` and
  `sparse_determinants.jl`; `Benchmarks/RatParser.jl` (merged with the signed parser of
  `Code/becnhmarks/methods/BoT.jl`) is `packages/Combinatorics/latte.jl`; the black boxes of
  `deprecated/Blackboxes.jl` (`hypercube_brion`, `cone_sum`) and `native_simplify_count` are in
  `packages/Combinatorics/generating_functions.jl`; the benchmarks in
  `packages/Combinatorics/benchmarks/`, `Applications/` in `packages/Combinatorics/scripts/`;
  `deprecated/`, `Purgatory/`, `Code/G4.jl`, `Code/becnhmarks/` in
  `packages/Combinatorics/archive/` (not loaded); the tests in
  `packages/Combinatorics/test/gfpolyhedraarithmetic.jl`. See `packages/Combinatorics/README.md`.

### Reorganized (consolidation step 1, 2026)

The code above is being reorganized by mathematical concept; the authors are unchanged and
each consolidated file lists the authors of its code in its header.

- `packages/Symbolic/` (`alcyon.Symbolic`): POGA's `Value` (İsmail Tapan), the `gizem` files
  (Gizem Sungu) and alcyon's `src/Symbolics/`. See `packages/Symbolic/README.md`.
- `packages/Geometry/cones.jl` (`alcyon.Geometry.PolyhedralCone`, `Ray`, ...): the cone code of
  POGA and POGASymbolic (İsmail Tapan) and alcyon's `Cone`/`Ray` (Zafeirakis
  Zafeirakopoulos). See `packages/Geometry/README.md`.
- `packages/LinearAlgebra/polyhedral_omega.jl` (`alcyon.LinearAlgebra.PolyhedralOmega`):
  POGA's algorithm (İsmail Tapan). See `packages/LinearAlgebra/README.md`.

### Reorganized (consolidation step 2, 2026)

- `packages/Algebra/` (`alcyon.Algebra`): `src/Algebra.jl`, `src/Algebra/Structures.jl`,
  `src/Algebra/Symbols.jl` (Zafeirakis Zafeirakopoulos; docstrings by Sena Erdoğan) as
  `Algebra.jl`, `structures.jl`, `symbols.jl`; new `backends.jl` (wrappers of Nemo).
- `packages/Algebra/Polynomials/` (`alcyon.Algebra.Polynomials`): alcyon's polynomial types,
  backed by Nemo / AbstractAlgebra, with the algorithms of the SLV port; `RootIsolation/`
  (`alcyon.Algebra.Polynomials.RootIsolation`): the root-isolation algorithms of the SLV port,
  h sabri and Milne. See their READMEs.
- `packages/Arithmetic/` (`alcyon.Arithmetic`): real algebraic numbers (SLV port), continued
  fractions and number helpers (h sabri), intervals (SLV port) and `Box2D` (PTOPO, Christina
  Katsamaki). See `packages/Arithmetic/README.md`.
- `packages/LinearAlgebra/`: `src/LinearAlgebra.jl` and `src/LinearAlgebra/*.jl` (Zafeirakis
  Zafeirakopoulos; `SymbolicMatrix` also Gizem Sungu) as `LinearAlgebra.jl`, `matrix.jl`,
  `linear_system.jl`, `symbolic_matrix.jl`.

### Reorganized (consolidation step 3, 2026)

- `packages/Geometry/polyhedra.jl`, `polytopes.jl`, `fans.jl`, `polyhedra_backend.jl`:
  alcyon's `Polyhedron`, `Polytope`, `PolyhedralFan` and `normal_fan` (skeletons by Zafeirakis
  Zafeirakopoulos, filled in; Polyhedra.jl + CDDLib backend; cone helpers by İsmail Tapan from
  MinkowskiDecomposition). `packages/Geometry/compat.jl`: `alcyon.Polyhedra` (alias).
- MinkowskiDecomposition (İsmail Tapan) and PTOPO (Christina Katsamaki): see their sections.
- XLVII-47's `minkDecomp` files: `packages/Geometry/alternatives/`.
- See `packages/Geometry/README.md`; each file's header lists the origin of its code.

### Reorganized (consolidation step 4, 2026)

- `packages/Algebra/rational_functions.jl` (`alcyon.Algebra.RationalGeneratingFunction`): one
  exact type for sums of `c x^a / Π (1 - x^b)`, unifying POGA's and POGASymbolic's rational
  functions (İsmail Tapan; `ComputeRationalFunction`, `ComputeRationalFunctionStr`,
  `CallableRationalFunction` remain as compatibility wrappers) and GFPolyhedraArithmetic's
  `.rat` representation (Betsani, Zafeirakis Zafeirakopoulos).
- `packages/Algebra/Polynomials/sparse_interpolation.jl`, `sparse_determinants.jl`: sparse
  interpolation of GFPolyhedraArithmetic (Betsani, Zafeirakis Zafeirakopoulos).
- `packages/Combinatorics/` (`alcyon.Combinatorics`): `src/Combinatorics.jl` and
  `src/Combinatorics/Complex.jl` (the alcyon skeleton, first in Sena Erdoğan's commit c74b82c;
  Zafeirakis Zafeirakopoulos) as `Combinatorics.jl` and `complexes.jl`; the generating-function
  arithmetic of polyhedra and the LattE formats of GFPolyhedraArithmetic (see its section).
- `packages/Algebra/Polynomials/multivariate.jl`: `mgcd`, `content(p, v)`, `normalize`, from
  the PTOPO port (Christina Katsamaki's PTOPO; `mgcd` written for the port).
- `packages/Geometry/Curves/` (`alcyon.Geometry.Curves`): the PTOPO port (parametric curve
  topology, Christina Katsamaki) and the curve code of step 3; see the PTOPO entry below.

### Julia ports of Maple packages: SLV, Milne, PTOPO

Ported to Julia for Alcyon in 2026 (with Claude). The algorithms belong to the original
Maple authors; each README lists the differences from the Maple code.

- Port of **SLV**, a Maple library for real algebraic numbers and real solving. No author is
  recorded in its source files. Taken from the copies in https://github.com/zafeirakopoulos/milne
  and https://github.com/zafeirakopoulos/PTOPO. Formerly `packages/Algebra/Polynomials/SLV/`;
  since consolidation step 2: the polynomial algorithms in `packages/Algebra/Polynomials/`
  (`multivariate.jl`, `subresultants.jl`), the solvers in
  `packages/Algebra/Polynomials/RootIsolation/` (`descartes.jl`, `bivariate.jl`), the real
  algebraic numbers and intervals in `packages/Arithmetic/` (`real_algebraic_numbers.jl`,
  `intervals.jl`, `continued_fractions.jl`); `alcyon.Algebra.Polynomials.SLV` is an alias module.
- Port of **Milne**, real root isolation of bivariate systems via Milne's volume function.
  Maple original by Zafeirakis Zafeirakopoulos, https://github.com/zafeirakopoulos/milne.
  Formerly `packages/Algebra/Polynomials/Milne/`; since consolidation step 2
  `packages/Algebra/Polynomials/RootIsolation/milne.jl` (alias module
  `alcyon.Algebra.Polynomials.Milne`).
- `alcyon.Geometry.Curves` (formerly `alcyon.Geometry.PTOPO`): port of **PTOPO**, parametric
  curve topology (the topology of parametric curves). Maple original by Christina Katsamaki,
  https://github.com/zafeirakopoulos/PTOPO. Its `Box2D` is in
  `packages/Arithmetic/intervals.jl` since consolidation step 2. Since consolidation step 4 the
  code is the nested module `alcyon.Geometry.Curves`: `packages/Geometry/Curves/ParametricCurves.jl`
  (curves and topology), `drawing.jl` (`draw`, `draw_svg`); tests and README in
  `packages/Geometry/Curves/`; `mgcd` (written for the port), `content(p, v)` and `normalize` are
  in `packages/Algebra/Polynomials/multivariate.jl`; `alcyon.Geometry.PTOPO` is a deprecated
  alias module. Formerly `packages/Geometry/PTOPO/src/PTOPO.jl`, then (step 3)
  `packages/Geometry/curves.jl` and `packages/Geometry/ptopo.jl`.

### MathData: `packages/MathData/`

- Written for Alcyon in 2026 (with Claude) as the programming interface from Alcyon to
  math-data: readers for its data formats and a client for its server API.

### Data from math-data: `data/math-data/`

- **Upstream:** https://github.com/zafeirakopoulos/math-data (branch `new-dev`). The data
  files were added by Zafeirakis Zafeirakopoulos and Gizem Sungu (gizemsungu).
- Other contributors to the (non-Julia) web application, as git names: Elif Seyma Armağan,
  yilmazedis, Yunus Emre Avcı, Yakup Türkan, emekcagriyerman, M. Oğuzhan Ataman,
  hakantoker13, Adem Kaya, erayozkan7, burcuakar, Eda Bahrioğlu, Can Telek, SiyahaS,
  Sinan (sinansari), erayatolyedijital, İsmail Tapan.
- `local/third_party/`: DIMACS graph-colouring benchmark instances (`.col`) and their
  JSON conversions. Third-party data from the DIMACS challenge.
- Only the data was merged; the Python/Django application was not (not Julia).

### MinkowskiDecomposition — `packages/Geometry/` (code) and `packages/Geometry/MinkowskiDecomposition/` (docs)

Since consolidation step 3 the code is part of `alcyon.Geometry`:
`packages/Geometry/minkowski_decomposition.jl` (was `src/MinkowskiDecompositionPolyhedra.jl`
and `src/MinkowskiDecomposition.jl`), `chamber_complex.jl` (`src/ChamberComplex.jl`),
`polyhedra_backend.jl` (`src/Helpers.jl`), `test/minkowski_decomposition.jl`
(`test/runtests.jl`), `scripts/minkowski_decomposition_gui.jl` (`gui.jl`),
`benchmarks/minkowski_decomposition.{jl,out}` (`benchmarks.jl`, `benchmark.out`);
`alcyon.Geometry.MinkowskiDecomposition` is a deprecated alias module. These files remain under
the GPL-3.0. `packages/Geometry/MinkowskiDecomposition/` keeps the `LICENSE`, `README.md`,
`docs/`, `report/` and `presentations/`.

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
