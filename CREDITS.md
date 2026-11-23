# Credits

Alcyon brings together work by several contributors. This file lists who wrote what.
When you add or merge code, add an entry here.

## Project

- **Alcyon** — Zafeirakis Zafeirakopoulos (creator, maintainer)

## Finding the original authors

All upstream history is kept, but much of it was brought in with `git subtree add` or merged
under a path prefix, and `git log --follow` stops at such a merge: on a merged file it shows
only the commits after the merge. To find the original authors:

- `git blame -C -C -C <file>` attributes every line to the commit that wrote it, across moves,
  copies and merges (three `-C` are needed for code that was split or merged into other files);
- `git log <merge>^2 -- <upstream path>` shows the upstream history before the merge (the
  merge commits and upstream paths are in `merge.md`), e.g.
  `git log a87a3874^2 -- julia/src/Sturm/Sturm.jl` for h sabri's Sturm code.

`.mailmap` maps the git identities of each contributor to one name: `origin` and
`sena-erdogan` are Sena Erdoğan; `akusgulu` (two emails) is Abdullah Küsgülü; `zaf` and the
MacBook-local identity are Zafeirakis Zafeirakopoulos; İsmail Tapan's two emails (and two
Unicode spellings of the name) are one identity. So `git shortlog -sne` counts each person
once.

## Components

### Alcyon core: `src/`, `docs/`, `makeDocs.jl`, `Project.toml`

Merged with full history from the `dev` branch of https://gitlab.com/alcyon-lab/alcyon.jl
(upstream commit `3ec5e13`, 2023-02-15). To see who changed what, run `git blame -C -C -C`
on any file (see "Finding the original authors" below).

- **Zafeirakis Zafeirakopoulos**: package definition (2021), Geometry (`Point`, `Line`),
  and Polyhedra (`Vertex`, `Ray`, `Cone`, `Fan`, `Polyhedron`, `Polytope`), 2021. (The Algebra
  and LinearAlgebra modules are now in `src/Algebra/` and `src/LinearAlgebra/`; the
  Polyhedra types in `src/Geometry/` (`polyhedra.jl`, `polytopes.jl`, `fans.jl`, and
  `compat.jl` for the alias module `alcyon.Polyhedra`, formerly `src/Polyhedra.jl`); since
  consolidation step 5 the AI and Optimization modules are `src/AI/` and
  `src/Optimization/`; from consolidation step 5 to the layout restructure of 2026 the
  modules were in `packages/` and `src/` held only `src/alcyon.jl`.)
- **Sena Erdoğan**: Documenter.jl documentation setup (`doc/`, now `docs/`, `makeDocs.jl`), docstrings,
  contributor guidelines page (2022–2023). Sena's commit `c74b82c` ("added missing files
  and folders", 2022-02-22) is also where the AI, Algebra, Combinatorics, Linear Algebra,
  Optimization and Symbolics modules first appear in the history. The commit message
  suggests these files may have been brought in from elsewhere, so their original author
  is not certain from git alone.
- Generated `doc/assets/` files come from Documenter.jl.

### Other alcyon-lab/alcyon.jl branches (merged with full history)

All branches of https://gitlab.com/alcyon-lab/alcyon.jl were merged into this branch with
their history. Their tips are also kept as local `alcyon-lab/*` branches.

| Branch | Author(s) | What it contributed | Where it is now |
|---|---|---|---|
| `RootIsolation` | h sabri (git name) | Real root isolation (Vincent, Sturm), continued-fraction algebraic numbers, datasets and benchmarks, 2021–2023 | since consolidation step 2: `src/Algebra/Polynomials/RootIsolation/` (`sturm.jl`, `vincent.jl`, `polynomial_utility.jl`: identical to the standalone version, collapsed; since the reorganization by concept `PolynomialUtility` is a compatibility module in `src/Algebra/Polynomials/compat.jl` and its root bounds are in `src/Algebra/Polynomials/root_bounds.jl`; the benchmarks in `benchmarks/Algebra/Polynomials/RootIsolation/branch/`, the dataset generators in `data/alcyon-lab-RootIsolation/generators/`; the tests merged into `test/Algebra/Polynomials/RootIsolation/runtests.jl`) and `src/Arithmetic/continued_fractions.jl` (`AlgebraicNumber.jl`); formerly `packages/Algebra/Polynomials/RootIsolationBranch/` (alias module `alcyon.Algebra.Polynomials.RootIsolationBranch`); results in `data/alcyon-lab-RootIsolation/` |
| `citation-project` | Abdullah Küsgülü (also as akusgulu) | `Citation` module: citation parser, dblp lookup, bibfile generation, CLI, 2021–2023 | `src/Citation/` (subpackage `alcyon.Citation`; since the concept-placement pass the module file `Citation.jl` holds the recording API, `dblp.jl` the DBLP lookups, `sources.jl` `cite_from_file`, `replace_queries`) |
| `ComputationGraphs` | Haktan Bilgehan Dilber | Web-based computation graph editor (Genie), 2023 | since consolidation step 5: `src/ComputationGraphs/` (`alcyon.ComputationGraphs`: `graphs.jl`, `editor.jl`, `assets/`; web server in `ext/AlcyonGenieExt.jl`; `alcyon.ComputationGraphs.CompGraphEditor` is a deprecated alias); formerly the subpackage `packages/ComputationGraphs/CompGraphEditor/` |
| `minkDecomp` | XLVII-47 (git name; email mucahitucer) | Earlier Minkowski decomposition and chamber complex implementation (Oscar), 2022 | since the clean-up of 2026: ported off Oscar, as `minkowski_decomposition(P; method = :normal_fan / :chamber)` and `chamber_complex(A; method = :subsets)`, in `src/Geometry/type_cones.jl` (the type cone from the normal fan), `src/Geometry/chamber_complex.jl` (U(A), the basis cones, the chamber of b, the chamber complex by subsets) and `src/Geometry/cones.jl` (generic helpers on Polyhedra.jl polyhedra), tests in `test/Geometry/chamber_complex.jl` and `test/Geometry/minkowski_decomposition.jl` (first in `packages/Geometry/minkowski_alternatives.jl` and `packages/Geometry/test/minkowski_alternatives.jl`); from consolidation step 3 until then `packages/Geometry/alternatives/` (not loaded; tests with their own environment in `alternatives/test/`, which was `test/minkdecomp/` until step 5); formerly `src/MinkowskiDecomp/`, `src/ChamberComplex/` |
| `ML-optimal-method` | jin Hussein | ML-based optimal method selection (Flux), 2022 | since consolidation step 5: `src/AI/method_selection.jl` (a topic file of `alcyon.AI`, `ml_optimal_method.jl` until the concept-placement pass; tests in `test/AI/method_selection.jl`); formerly `src/ml_optimal_method/combined.jl` (tests in `test/ml_optimal_method/`) |
| `gizem` | Gizem Sungu (gizemsungu) | Types, index sets, expression utilities, 2021 | `src/{Init,Structures,Types,Util,Test}.jl` (reorganized into `src/Symbolic/`: `expressions.jl`, `piecewise.jl` (with `putUniqElement`, `Util.jl` until the concept-placement pass), the demo `scripts/Symbolic/piecewise_demo.jl`, tests `test/Symbolic/expressions.jl`, `test/Symbolic/piecewise.jl`; since 2026, when alcyon.Symbolic was dissolved, `src/Arithmetic/expressions.jl`, `src/Functions/piecewise.jl`, `scripts/Functions/piecewise_demo.jl`, `test/Arithmetic/expressions.jl`, `test/Functions/piecewise.jl`) |
| `PO` | Zafeirakis Zafeirakopoulos | Restructuring into `packages/`, a Polyhedral Omega (`PO`) draft, 2023 | n/a: `packages/` was dissolved in the layout restructure of 2026 (into `src/<M>/`, `test/<M>/`, ...); the root-level draft `alcyon.jl` (every include but Geometry commented out) was removed from the tree in consolidation step 5 and is kept in the history (`git log -- alcyon.jl`) |
| `devtools` | Zafeirakis Zafeirakopoulos | Package-creation tooling, 2023 | `devtools/createPackage.jl`, a PkgTemplates script for standalone packages; removed after the layout restructure (not in use: alcyon is one package), kept in the history |
| `master` | Zafeirakis Zafeirakopoulos | Old release branch, 2021 (nothing beyond `dev`) | n/a |
| `documenter` | Sena Erdoğan | Already part of `dev` | see above |

### PO with Expr support: from https://github.com/zafeirakopoulos/poga

- **Author:** İsmail Tapan (branch `po-expr`, 2023: `EliminateLastCoordinate` with `Expr`
  support, `README-ismail.md`), on top of the `PO` branch above.
- **Where:** `packages/Geometry/src/` (now the topic files of `src/Geometry/`), and
  `README-ismail.md` (run notes of the superseded PO prototype; it was
  `scripts/Combinatorics/README-po-expr.md` until the layout restructure, then removed as not
  in use; kept in the history). The PO prototype files `packages/LinearAlgebra/PolyhedralOmega.jl` and
  `packages/LinearAlgebra/types.jl` were removed from the tree (they are kept in the history);
  see the POGA section below.
- `src/LinearAlgebra/SmithNormalForm/` (`alcyon.LinearAlgebra.SmithNormalForm`; was
  `packages/SmithNormalForm/` until consolidation step 5) is a vendored copy of
  **SmithNormalForm.jl** by Art (https://github.com/wildart/SmithNormalForm.jl), © 2017 (its
  README is in the documentation, `docs/src/LinearAlgebra/index.md`; its `LICENSE.md` was removed in
  the clean-up of 2026, with the other licence files below `packages/`, and remains in the
  history). The vendored SmithNormalForm is scheduled for removal.

### POGA: `packages/LinearAlgebra/PolyhedralOmega/` and `packages/LinearAlgebra/POGASymbolic/` (now `src/LinearAlgebra/polyhedral_omega.jl` and `src/Optimization/integer_optimization.jl`)

- **Author:** İsmail Tapan
- **Upstream:** https://github.com/ismltpn/POGA
- `packages/LinearAlgebra/PolyhedralOmega/` (module `alcyon.LinearAlgebra.POGA`): `master` branch (Polyhedral Omega with AbstractAlgebra.jl, up to 2024-03-02).
  This PolyhedralOmega subpackage is İsmail Tapan's POGA, the finished version of the PO
  prototype (`packages/LinearAlgebra/PolyhedralOmega.jl` and `types.jl`: Zafeirakis
  Zafeirakopoulos 2023-05, İsmail Tapan 2023-10). The prototype was removed from the tree but is
  kept in the history (`git log -- packages/LinearAlgebra/PolyhedralOmega.jl`); its test cases are
  in `test/LinearAlgebra/prototype_cases.jl`.
- `packages/LinearAlgebra/POGASymbolic/` (`alcyon.LinearAlgebra.POGASymbolic`): `symbolic.jl` branch (a Symbolics.jl variant). The two
  diverged, so they were kept side by side at the merge.
- Where they are now (concept-placement pass, 2026, and the owner's decisions of 2026): the
  algorithm (both variants, one implementation: POGASymbolic is `output = :symbolics`) in
  `src/LinearAlgebra/polyhedral_omega.jl`, as the method `solve(S::LinearSystem{ZZ,NN};
  output)` of `alcyon.LinearAlgebra.solve` (it was `alcyon.Combinatorics.PolyhedralOmega` /
  `polyhedral_omega` until 2026, in `src/Combinatorics/` from the concept-placement pass to
  2026); its variant with an objective function, integer
  optimization, in `src/Optimization/integer_optimization.jl` (`solve(S, f, values)`); the
  cone code and `MacmahonLifting` in `src/Geometry/cones.jl`, `Value` in `src/Symbolic/` (since
  2026 `Symbolic{D}`, `src/Arithmetic/symbolic.jl`),
  POGASymbolic's `CallableRationalFunction` in `src/Algebra/rational_functions.jl`; the scripts
  and the tests (with the prototype's cases) in `scripts/LinearAlgebra/`,
  `test/LinearAlgebra/` and `test/Optimization/`. The deprecated alias modules
  `alcyon.LinearAlgebra.POGA` and `alcyon.LinearAlgebra.POGASymbolic` were removed in 2026
  (see merge.md, "Polyhedral Omega as solve").

### RootIsolation: `src/Algebra/Polynomials/RootIsolation/`, `src/Arithmetic/` and `data/rootisolation/`

- **Author:** h sabri (git name, hsabri75)
- **Upstream:** https://github.com/hsabri75/rootisolation. Julia code was merged with its
  history (filtered to Julia files). The datasets and results (`.pol`, `.dat`, `.json`,
  `.txt`) were copied to `data/rootisolation/`.
- A newer, standalone version of the `RootIsolation` branch above (real root isolation
  thesis work: Vincent, Sturm, algebraic numbers, benchmarks against Oscar and MPSolve).
- Since consolidation step 2: `julia/src/{Sturm,Vincent,PolynomialUtility}` are
  `RootIsolation/{sturm,vincent,polynomial_utility}.jl` (since the reorganization by concept
  `PolynomialUtility` is the compatibility module `RootIsolationBranch.PolynomialUtility` in
  `src/Algebra/Polynomials/compat.jl`, also bound as `RootIsolation.PolynomialUtility`,
  and its root bounds are `src/Algebra/Polynomials/root_bounds.jl`); `julia/src/AlgebraicNumbers/AlgebraicNumber.jl`
  (which did not load) is merged into `src/Arithmetic/continued_fractions.jl`;
  `julia/benchmark/` is `benchmarks/Algebra/Polynomials/RootIsolation/` and the dataset
  generators `data/rootisolation/generators/` (`data_generators/` of the module folder until
  the layout restructure of 2026); `julia/Test/` is
  `test/Algebra/Polynomials/RootIsolation/upstream/` (h sabri's test scripts) and
  `test/Algebra/Polynomials/RootIsolation/polynomial_utility.jl` (`Test/PolynomialUtilityTest.jl`);
  `graph/`, `mpsolve/` are in `scripts/Algebra/Polynomials/RootIsolation/`; the number helpers are in `src/Arithmetic/numbers.jl`
  (`signCount`, `serializeVector` back in `PolynomialUtility` since the reorganization by
  concept).
- Dropped (not in use): the commented-out draft of an alternative VAS in `Vincent.jl`,
  `CF(A, M::Function, intervals)`, which was never loaded; it is in the history
  (`git show merged-layout:packages/Algebra/Polynomials/RootIsolation/julia/src/Vincent/Vincent.jl`).
- The graph scripts' copy of `FileUtility.jl` (byte-identical) was removed in 2026; they use
  `benchmarks/Algebra/Polynomials/RootIsolation/FileUtility.jl`.

### GFPolyhedraArithmetic: `src/Combinatorics/`, `src/Algebra/Polynomials/` and `data/GFPolyhedraArithmetic/`

- **Authors:** Betsani (git name; the email suggests Eugenia Betsani) and Zafeirakis Zafeirakopoulos, 2026
- **Upstream:** https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic,
  branches `main` and `Test`. Julia code was merged with its history (filtered to Julia
  files). The LattE inputs and `.rat` generating functions were copied to
  `data/GFPolyhedraArithmetic/`. The papers, slides and LaTeX were not merged (not Julia).
- Arithmetic of generating functions of polyhedra: Ben-Or–Tiwari / Berlekamp–Massey
  sparse interpolation, monomial counting, benchmarks against LattE.
- Formerly `packages/Geometry/GFPolyhedraArithmetic/` (`alcyon.Geometry.GFPolyhedraArithmetic`,
  now a deprecated alias module). Since consolidation step 4: `Code/Functions.jl` and
  `Code/MatrixBOT.jl` are `src/Algebra/Polynomials/sparse_interpolation.jl` and
  `sparse_determinants.jl` (since the reorganization by concept `determinants.jl`, with
  MatrixBOT's `benortiwari` in `sparse_interpolation.jl`); `Benchmarks/RatParser.jl` (merged with the signed parser of
  `Code/becnhmarks/methods/BoT.jl`) is `src/Combinatorics/latte.jl`; the black boxes of
  `deprecated/Blackboxes.jl` (`hypercube_brion`, `cone_sum`) and `native_simplify_count` are in
  `src/Combinatorics/generating_functions.jl` (since the concept-placement pass:
  `cone_sum` there, `hypercube_brion` in `src/Geometry/lattice_points.jl`,
  `native_simplify_count` and `load_rat_blackbox(f)` in
  `src/Algebra/rational_function_simplification.jl`, the compatibility names `parse_rat`,
  `parse_monomial` in the alias module, `src/Combinatorics/compat.jl`); the benchmarks in
  `benchmarks/Combinatorics/`, `Applications/` in `scripts/Combinatorics/`;
  `deprecated/`, `Purgatory/`, `Code/G4.jl`, `Code/becnhmarks/` were in
  `packages/Combinatorics/archive/` (not loaded) until the clean-up of 2026 removed them (they
  remain in the history of the repository); the tests in
  `test/Combinatorics/compat.jl` (`gfpolyhedraarithmetic.jl` until the concept-placement pass). See `docs/src/Combinatorics/index.md`.

### Reorganized (consolidation step 1, 2026)

The code above is being reorganized by mathematical concept; the authors are unchanged and
each consolidated file lists the authors of its code in its header.

- `src/Symbolic/` (`alcyon.Symbolic`): POGA's `Value` (İsmail Tapan), the `gizem` files
  (Gizem Sungu) and alcyon's `src/Symbolics/`. Dissolved in 2026: `Value` (merged with the tag
  `Symbolic{D}`) and the expression utilities in `src/Arithmetic/` (`symbolic.jl`,
  `expressions.jl`), the piecewise structures in the new module alcyon.Functions,
  `src/Functions/piecewise.jl`. See `docs/src/Arithmetic/index.md` and
  `docs/src/Functions/index.md`.
- `src/Geometry/cones.jl` (`alcyon.Geometry.PolyhedralCone`, `Ray`, ...): the cone code of
  POGA and POGASymbolic (İsmail Tapan) and alcyon's `Cone`/`Ray` (Zafeirakis
  Zafeirakopoulos). See `docs/src/Geometry/index.md`.
- `packages/LinearAlgebra/polyhedral_omega.jl` (`alcyon.LinearAlgebra.PolyhedralOmega`):
  POGA's algorithm (İsmail Tapan); since the concept-placement pass
  `src/Combinatorics/polyhedral_omega.jl`, since 2026 `src/LinearAlgebra/polyhedral_omega.jl`
  (`solve(::LinearSystem{ZZ,NN})`, the objective variant in
  `src/Optimization/integer_optimization.jl`). See `docs/src/LinearAlgebra/index.md` and
  `docs/src/Optimization/index.md`.

### Reorganized (consolidation step 2, 2026)

- `src/Algebra/` (`alcyon.Algebra`): `src/Algebra.jl`, `src/Algebra/Structures.jl`,
  `src/Algebra/Symbols.jl` (Zafeirakis Zafeirakopoulos; docstrings by Sena Erdoğan) as
  `Algebra.jl`, `structures.jl`, `symbols.jl`; new `backends.jl` (wrappers of Nemo).
- `src/Algebra/Polynomials/` (`alcyon.Algebra.Polynomials`): alcyon's polynomial types,
  backed by Nemo / AbstractAlgebra, with the algorithms of the SLV port; `RootIsolation/`
  (`alcyon.Algebra.Polynomials.RootIsolation`): the root-isolation algorithms of the SLV port,
  h sabri and Milne. See `docs/src/Algebra/Polynomials/index.md` and `docs/src/Algebra/Polynomials/RootIsolation/index.md`.
- `src/Arithmetic/` (`alcyon.Arithmetic`): real algebraic numbers (SLV port), continued
  fractions and number helpers (h sabri), intervals (SLV port) and `Box2D` (PTOPO, Christina
  Katsamaki). See `docs/src/Arithmetic/index.md`.
- `src/LinearAlgebra/`: `src/LinearAlgebra.jl` and `src/LinearAlgebra/*.jl` (Zafeirakis
  Zafeirakopoulos; `SymbolicMatrix` also Gizem Sungu) as `LinearAlgebra.jl`, `matrix.jl`,
  `linear_system.jl`, `symbolic_matrix.jl`.

### Reorganized (consolidation step 3, 2026)

- `src/Geometry/polyhedra.jl`, `polytopes.jl`, `fans.jl`, `polyhedra_backend.jl`:
  alcyon's `Polyhedron`, `Polytope`, `PolyhedralFan` and `normal_fan` (skeletons by Zafeirakis
  Zafeirakopoulos, filled in; Polyhedra.jl + CDDLib backend; cone helpers by İsmail Tapan from
  MinkowskiDecomposition, in `cones.jl` since the concept-placement pass). `src/Geometry/compat.jl`: `alcyon.Polyhedra` (alias).
- MinkowskiDecomposition (İsmail Tapan) and PTOPO (Christina Katsamaki): see their sections.
- XLVII-47's `minkDecomp` files: `packages/Geometry/alternatives/` (until the clean-up of 2026,
  see the Clean-up section).
- See `docs/src/Geometry/index.md`; each file's header lists the origin of its code.

### Reorganized (consolidation step 4, 2026)

- `src/Algebra/rational_functions.jl` (`alcyon.Algebra.RationalGeneratingFunction`): one
  exact type for sums of `c x^a / Π (1 - x^b)`, unifying POGA's and POGASymbolic's rational
  functions (İsmail Tapan; `ComputeRationalFunction`, `ComputeRationalFunctionStr`,
  `CallableRationalFunction` remained as compatibility wrappers; in 2026 the first two were
  removed, their outputs are `to_fraction` / `expression_string` of the generating function) and GFPolyhedraArithmetic's
  `.rat` representation (Betsani, Zafeirakis Zafeirakopoulos).
- `src/Algebra/Polynomials/sparse_interpolation.jl`, `determinants.jl` (formerly
  `sparse_determinants.jl`): sparse interpolation of GFPolyhedraArithmetic (Betsani, Zafeirakis Zafeirakopoulos).
- `src/Combinatorics/` (`alcyon.Combinatorics`): `src/Combinatorics.jl` and
  `src/Combinatorics/Complex.jl` (the alcyon skeleton, first in Sena Erdoğan's commit c74b82c;
  Zafeirakis Zafeirakopoulos) as `Combinatorics.jl` and `complexes.jl` (since the
  concept-placement pass `src/Geometry/complexes.jl`); the generating-function
  arithmetic of polyhedra and the LattE formats of GFPolyhedraArithmetic (see its section).
- `src/Algebra/Polynomials/multivariate.jl`: `mgcd`, `content(p, v)`, `normalize`, from
  the PTOPO port (Christina Katsamaki's PTOPO; `mgcd` written for the port); since the
  reorganization by concept also `normalize_fraction` and `mobius_substitution` (the port's
  `_reduce`, `_homsubs`), `src/Algebra/Polynomials/numerical_roots.jl` (`complex_roots`, the
  port's `_complex_roots`) and `sort_algebraic` in `src/Arithmetic/real_algebraic_numbers.jl`
  (the port's `_sortalg`).
- `src/Geometry/Curves/` (`alcyon.Geometry.Curves`): the PTOPO port (parametric curve
  topology, Christina Katsamaki) and the curve code of step 3; see the PTOPO entry below.

### Reorganized (consolidation step 5, 2026)

The last consolidation step: every subpackage on the standard layout
(`packages/<Concept>/<Concept>.jl`, topic files, nested submodules, `test/`, a `README.md` until the documentation step;
no `src/` folders, `src/` holds only `src/alcyon.jl`; checked by `test/layout.jl`). The layout
restructure of 2026 replaced it by one module tree replicated in `src/`, `test/`, `docs/src/`,
`benchmarks/` and `scripts/` (see "Layout restructure" below). Paths given as the place where
something is now are current; paths of earlier stages are marked as such ("formerly", "until",
"was", "from").

- `src/Visualization/` (`alcyon.Visualization`): all visualization. The curve drawing of
  the PTOPO port (**Christina Katsamaki**'s `draw`; `curves.jl`, the SVG writer `svg.jl`), the
  data preparation of **İsmail Tapan**'s `VisualizeDecomposition` (`minkowski_decomposition.jl`)
  and his GLMakie figure (`ext/AlcyonGLMakieExt.jl`, now the `:glmakie` backend) and GUI
  (`scripts/Visualization/minkowski_decomposition_gui.jl`); new: `Drawing`, the drawing data of points, rays,
  cones, polytopes, polyhedra and fans, `visualize`, the backend registry.
- `src/AI/` (`alcyon.AI`): `src/AI.jl`, `src/AI/Autoencoders.jl` (first in **Sena
  Erdoğan**'s commit c74b82c; `Autoencoder2` fixed for the current Flux API) as `AI.jl`,
  `autoencoders.jl`; **jin Hussein**'s `src/ml_optimal_method/combined.jl` as the loadable
  `ml_optimal_method.jl` (now `method_selection.jl`; the script part removed, `run_experiment`
  ported to the explicit Flux API); tests from `test/core/ai.jl` and `test/ml_optimal_method/`.
- `src/Optimization/` (`alcyon.Optimization`): `src/Optimization.jl` and
  `LinearOptimization.jl` (**Zafeirakis Zafeirakopoulos**'s skeleton) as `Optimization.jl`,
  `linear_optimization.jl` (empty; removed in 2026, when the module got
  `integer_optimization.jl`, **İsmail Tapan**'s objective variant of Polyhedral Omega).
- `src/Citation/Citation.jl` (**Abdullah Küsgülü**; split into `Citation.jl`, `dblp.jl`,
  `sources.jl` in the concept-placement pass), `src/MathData/MathData.jl`: flattened out
  of `src/`.
- `src/ComputationGraphs/` (**Haktan Bilgehan Dilber**): the subpackage `CompGraphEditor`
  became `graphs.jl`, `editor.jl`, `assets/` of `alcyon.ComputationGraphs`.
- `src/LinearAlgebra/SmithNormalForm/` (**Art**'s SmithNormalForm.jl, vendored): moved
  from `packages/SmithNormalForm/`; its tests run with the root suite now.
- `src/Geometry/{points,lines,vertices,abstract_polyhedra}.jl` (**Zafeirakis
  Zafeirakopoulos**): the renamed `Point.jl`, `Line.jl`, `Vertex.jl`, `AbstractPolyhedron.jl`
  (`vertices.jl` merged into `points.jl` in the concept-placement pass).
- Root-level leftovers: the PO-era draft `alcyon.jl` removed (history), `README-ismail.md`
  (**İsmail Tapan**) → `packages/LinearAlgebra/scripts/README-po-expr.md` (removed after the
  layout restructure, kept in the history), the CI files of
  POGASymbolic and the Project.toml of SmithNormalForm removed.

### Reorganized (concept-placement pass, 2026)

Functions and files moved to the concept they belong to (a placement audit); the authors are
unchanged, every moved function carries a "from …, original author …" comment, and merge.md
("Concept-placement pass") lists the moves.

- Polyhedral Omega (**İsmail Tapan**'s POGA and POGASymbolic; **Zafeirakis Zafeirakopoulos**'s
  prototype and `solve(::LinearSystem{ZZ,NN})`): `src/Combinatorics/polyhedral_omega.jl`
  (from `src/LinearAlgebra/`; back in `src/LinearAlgebra/` since 2026), POGASymbolic merged into it; `MacmahonLifting` and the
  `Num` substitution in `src/Geometry/cones.jl`; `CallableRationalFunction` in
  `src/Algebra/rational_functions.jl`; tests and scripts in `test/Combinatorics/` and
  `scripts/Combinatorics/`, since 2026 in `test/LinearAlgebra/` and `scripts/LinearAlgebra/`
  (`LICENSE.POGA` was in
  `packages/Combinatorics/` until the clean-up of 2026 removed it).
- Brion's theorem for polytopes, tangent cones, lattice points (consolidation step 4; the
  hypercube black boxes of GFPolyhedraArithmetic, **Betsani**, **Zafeirakis Zafeirakopoulos**):
  `src/Geometry/polytopes.jl` (`tangent_cones`) and `src/Geometry/lattice_points.jl`
  (from `src/Combinatorics/`), with `count_lattice_points(f)` (from
  `src/Algebra/rational_functions.jl`); the simplification by sparse interpolation
  (`count_monomials`, `laurent_polynomial`, `native_simplify_count`, `load_rat_blackbox(f)`;
  GFPolyhedraArithmetic) in `src/Algebra/rational_function_simplification.jl`;
  `latte_string` in `src/Combinatorics/latte.jl` (from Algebra); the
  GFPolyhedraArithmetic test renamed `test/Combinatorics/compat.jl`.
- `test/core/linearalgebra.jl` (**Zafeirakis Zafeirakopoulos**) →
  `test/LinearAlgebra/{matrices,linear_systems}.jl`.
- Geometry (**Zafeirakis Zafeirakopoulos**'s alcyon code unless noted):
  `AbstractPoint`, `AbstractLine` from the module file to `points.jl`, `lines.jl` (now the
  supertypes of `Point`, `Vertex`, `Line`); `Vertex` (`vertices.jl`, removed; edits by **İsmail
  Tapan**) into `points.jl`; `AbstractComplex` (the alcyon skeleton, **Sena Erdoğan**'s commit
  c74b82c) with `packages/Combinatorics/complexes.jl` (git mv) to
  `src/Geometry/complexes.jl`, and `AbstractPolyhedralComplex` from `fans.jl` into it
  (`alcyon.Combinatorics.AbstractComplex`, `PolyhedralComplex` kept as compatibility names);
  the integral facet system of a polyhedron (`_integral_facet_system`) from
  `minkowski_decomposition.jl` to `polyhedra.jl`, with `_primitive_inequality` in `cones.jl`;
  `box(lo, hi)` in `polyhedra.jl` (from `_box_polytope` of `src/Visualization/polyhedra.jl`);
  MinkowskiDecomposition's code (**İsmail Tapan**): `BuildPolyhedraPolytope`,
  `BuildHyperPlanesAndHalfSpaces` to `polyhedra_backend.jl`, the type cones to the new
  `type_cones.jl`, the helpers on Polyhedra.jl cones to `cones.jl`.
- `_exact`, `_exact_matrix`, `_rank` (exact linear algebra, consolidation step 1, **Zafeirakis
  Zafeirakopoulos**): from `src/Geometry/cones.jl` to
  `src/LinearAlgebra/exact_linear_algebra.jl`; `primitive_integer_vector` in
  `src/Arithmetic/numbers.jl` unifies `_primitive_integer` of `cones.jl` and `_primitive`
  of `src/Combinatorics/generating_functions.jl` (**Zafeirakis Zafeirakopoulos**).
- Curves (PTOPO port, **Christina Katsamaki**'s PTOPO): `_phi_at` is the public `point_at` of
  `src/Geometry/Curves/parametric_curves.jl` (replacing the test helper `coords` and
  Visualization's `_par`); PTOPO's `QQ` only in the alias module `alcyon.Geometry.PTOPO`.
- Symbolic (**Gizem Sungu**'s `gizem` branch; **İsmail Tapan**'s POGA `Value`): the tests of
  `packages/Symbolic/test/gizem.jl` split by topic into `test/Symbolic/expressions.jl` and
  `test/Symbolic/piecewise.jl` (with the former `test/core/symbolics.jl`, **Zafeirakis
  Zafeirakopoulos**), the `SymbolicMatrix` checks into
  `test/LinearAlgebra/matrices.jl`; the module's `scripts/gizem_demo.jl` renamed
  `piecewise_demo.jl` (`scripts/Symbolic/piecewise_demo.jl`, since 2026
  `scripts/Functions/piecewise_demo.jl`; the tests since 2026 `test/Arithmetic/` and
  `test/Functions/piecewise.jl`); `putUniqElement` from `Util.jl` (removed) into `piecewise.jl`;
  `createValue` renamed `createCaseValue` (`createValue` a deprecated alias); the arithmetic on
  expressions (`_add`, `_sub`, `_mul`, ..., consolidation step 1) from `value.jl` to
  `expressions.jl`.
- Root tests (**Zafeirakis Zafeirakopoulos**): `test/core/geometry.jl` →
  `test/Geometry/{points,lines}.jl`, `test/core/polyhedra.jl` →
  `test/Geometry/compat.jl`, `test/core/algebra.jl` →
  `test/Algebra/{structures,backends}.jl`, `test/core/toplevel.jl` →
  `test/toplevel.jl` (`test/core/` removed).
- `packages/AI/ml_optimal_method.jl` (**jin Hussein**) renamed `method_selection.jl`, its test
  likewise.
- Citation (**Abdullah Küsgülü**): the DBLP lookups of `Citation.jl` and `dblp_key` (2026) in
  the new `src/Citation/dblp.jl`, with the SPARQL fallback of the documentation build
  (`fetch_bibtex`, `sparql_record`, `bibtex_from_record`, 2026, from `docs/citations.jl`);
  `cite_from_file`, `replace_queries` to `sources.jl`.
- ComputationGraphs (**Haktan Bilgehan Dilber**): the dead `draw_graph` (GraphPlot) removed
  from `graphs.jl`.
- Visualization: the point-label colours of the PTOPO port's SVG writer (`POINT_COLORS` of
  `svg.jl`, **Christina Katsamaki**'s Maple colours) and their copy in the GLMakie extension
  (**İsmail Tapan**'s figure) are the one table `point_style` of `drawing.jl`.

### Clean-up (2026)

- XLVII-47's alternative Minkowski decomposition and chamber complex (**XLVII-47**, git name;
  email mucahitucer; alcyon-lab branch `minkDecomp`, 2022): the three files of
  `packages/Geometry/alternatives/` are ported off Oscar into
  `packages/Geometry/minkowski_alternatives.jl` (`MinkowskiDecomposition.jl` moved there with
  `git mv`, `MinDecompChamber.jl` and `ChamberComplex.jl` merged into it), as the methods
  `minkowski_decomposition(P; method = :normal_fan)`, `method = :chamber` and
  `chamber_complex(A; method = :subsets)`; their tests (`alternatives/test/runtests.jl`, moved
  with `git mv`) are `packages/Geometry/test/minkowski_alternatives.jl`, in the root suite.
  Later in the clean-up `minkowski_alternatives.jl` was folded into the concept files (alcyon
  organizes code by concept, and the methods are chosen by the `method` keyword): the type cone
  from the normal fan and `_type_cone_by` into `type_cones.jl`, U(A), the basis cones, the
  chamber of b and the chamber complex by subsets into `chamber_complex.jl`, the generic helpers
  on Polyhedra.jl polyhedra into `cones.jl`, with the `_xlvii_` helpers renamed by concept; the
  test file became `test/Geometry/chamber_complex.jl` (`git mv`), its Minkowski
  decomposition testset moved to `test/Geometry/minkowski_decomposition.jl`.
- Removed (not Julia code, or not in use; they remain in the history): the non-code material
  of MinkowskiDecomposition (**İsmail Tapan**: `docs/`, `report/`, `presentations/`, `LICENSE`),
  GFPolyhedraArithmetic's `archive/` (**Betsani**, **Zafeirakis Zafeirakopoulos**), the
  `.vscode/` editor settings of `data/rootisolation/` (**h sabri**), and the licence files
  `LICENSE.POGA` (**İsmail Tapan**) and `SmithNormalForm/LICENSE.md` (**Art**); the authors stay
  credited above.

### Layout restructure (2026)

- One module tree, replicated in top-level folders (**Zafeirakis Zafeirakopoulos**'s decision,
  carried out with Claude): `packages/<M>/` is dissolved into `src/<M>/` (sources),
  `test/<M>/` (tests), `docs/src/<M>/index.md` (the page; `doc/` renamed `docs/`),
  `benchmarks/<M>/` and `scripts/<M>/`; h sabri's dataset generators (`data_generators/`) are in
  `data/rootisolation/generators/` and `data/alcyon-lab-RootIsolation/generators/`, next to the
  data they produce. Every file was moved with `git mv` in a commit of its own, so the history
  and authorship of each file are kept: `git blame -C -C -C <file>` finds the original authors
  of each line (`git log --follow` stops at the subtree / prefixed merges that brought the
  code in; before them, `git log <merge>^2 -- <upstream path>`). Paths given as the place
  where something is now are current; paths of earlier stages are marked as such.
- The chamber complex (`src/Geometry/chamber_complex.jl`) defines U(A) and the chamber of b
  itself: İsmail Tapan's `BuildUACone`, its helpers and the algorithm of `BuildUAb` and
  `BuildCleanUAb` moved there from `type_cones.jl`, which defines the type cone through it;
  XLVII-47's chamber of b is the second method of the same function.
- The documentation got a user guide and a developer guide (`docs/src/user-guide/`,
  `docs/src/developer-guide/`); the contributor guidelines page is Sena Erdoğan's (2023), its
  content is from the merge.

### Julia ports of Maple packages: SLV, Milne, PTOPO

Ported to Julia for Alcyon in 2026 (with Claude). The algorithms belong to the original
Maple authors; the documentation (`docs/src/Algebra/Polynomials/index.md`, `docs/src/Algebra/Polynomials/RootIsolation/index.md`, `docs/src/Geometry/Curves/index.md`; the former READMEs) lists the differences from the Maple code.

- Port of **SLV**, a Maple library for real algebraic numbers and real solving. No author is
  recorded in its source files. Taken from the copies in https://github.com/zafeirakopoulos/milne
  and https://github.com/zafeirakopoulos/PTOPO. Formerly `packages/Algebra/Polynomials/SLV/`;
  since consolidation step 2: the polynomial algorithms in `src/Algebra/Polynomials/`
  (`multivariate.jl`, `subresultants.jl`, `bareiss_det` in `determinants.jl`), the solvers in
  `src/Algebra/Polynomials/RootIsolation/` (`descartes.jl`, `real_solving.jl`, formerly
  `bivariate.jl`; `root_bound` in `src/Algebra/Polynomials/root_bounds.jl`), the real
  algebraic numbers and intervals in `src/Arithmetic/` (`real_algebraic_numbers.jl`,
  `intervals.jl`, `continued_fractions.jl`); `alcyon.Algebra.Polynomials.SLV` is an alias module.
- Port of **Milne**, real root isolation of bivariate systems via Milne's volume function.
  Maple original by Zafeirakis Zafeirakopoulos, https://github.com/zafeirakopoulos/milne.
  Formerly `packages/Algebra/Polynomials/Milne/`; since consolidation step 2
  `src/Algebra/Polynomials/RootIsolation/milne.jl` (alias module
  `alcyon.Algebra.Polynomials.Milne`); its sign-permanence count `per` is in
  `src/Algebra/Polynomials/subresultants.jl` (module `PRS`) since the reorganization by
  concept.
- `alcyon.Geometry.Curves` (formerly `alcyon.Geometry.PTOPO`): port of **PTOPO**, parametric
  curve topology (the topology of parametric curves). Maple original by Christina Katsamaki,
  https://github.com/zafeirakopoulos/PTOPO. Its `Box2D` is in
  `src/Arithmetic/intervals.jl` since consolidation step 2. Since consolidation step 4 the
  code is the nested module `alcyon.Geometry.Curves`: `src/Geometry/Curves/parametric_curves.jl`
  (curves and topology); the drawing (`draw`, `draw_svg`; `drawing.jl` there until step 5) is
  `src/Visualization/curves.jl` and `svg.jl` (`alcyon.Visualization`, consolidation step 5);
  tests in `test/Geometry/Curves/` (its README is now `docs/src/Geometry/Curves/index.md`); `mgcd` (written for the port), `content(p, v)`
  and `normalize` are in `src/Algebra/Polynomials/multivariate.jl` (since the
  reorganization by concept also `normalize_fraction` and `mobius_substitution`, formerly
  `_reduce` and `_homsubs`; `complex_roots`, formerly `_complex_roots`, in
  `src/Algebra/Polynomials/numerical_roots.jl`; `sort_algebraic`, formerly `_sortalg`, in
  `src/Arithmetic/real_algebraic_numbers.jl`); `alcyon.Geometry.PTOPO`
  is a deprecated alias module. Formerly `packages/Geometry/PTOPO/src/PTOPO.jl`, then (step 3)
  `packages/Geometry/curves.jl` and `packages/Geometry/ptopo.jl`.

### Documentation: `docs/`, `makeDocs.jl` (2026)

- Written for Alcyon in 2026 (with Claude), on the Documenter site of **Sena Erdoğan**
  (2022–2023, see above): one page per subpackage in `doc/src/` (`docs/src/<Module>/index.md` since the layout restructure; the content of the subpackages'
  former `README.md` files, removed in this step; every credit they held is on the pages),
  `docs/make.jl` and `docs/citations.jl` (the "Citations by function" page and the bibliography
  `docs/src/refs.bib`, built from the `cite("DBLP:…")` calls with `alcyon.Citation`), the
  scanner `src/Citation/sources.jl`, the SPARQL fallback of the bibliography
  (`fetch_bibtex`, `sparql_record`, `bibtex_from_record`; in `src/Citation/dblp.jl` since
  the concept-placement pass), and docstrings for the exported names that had none.
  The `credits.md`, `merge.md` and `todo.md` pages of the developer guide are generated from
  `CREDITS.md`, `merge.md` and `ToDo.md`.

### MathData: `src/MathData/`

- Written for Alcyon in 2026 (with Claude) as the programming interface from Alcyon to
  math-data: readers for its data formats and a client for its server API (`MathData.jl`; was
  `src/MathData.jl` until consolidation step 5).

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

### MinkowskiDecomposition — `src/Geometry/`

Since consolidation step 3 the code is part of `alcyon.Geometry`:
`src/Geometry/minkowski_decomposition.jl` (was `src/MinkowskiDecompositionPolyhedra.jl`
and `src/MinkowskiDecomposition.jl`), `chamber_complex.jl` (`src/ChamberComplex.jl`),
`polyhedra_backend.jl` (`src/Helpers.jl`), and since the concept-placement pass
`type_cones.jl` (the type cones of both algorithms: `BuildUACone`, `BuildUAb`, `BuildCleanUAb`
and their helpers), `BuildPolyhedraPolytope` and `BuildHyperPlanesAndHalfSpaces` in
`polyhedra_backend.jl`, the helpers on Polyhedra.jl cones of `src/Helpers.jl` in `cones.jl`
(its last section), `test/Geometry/minkowski_decomposition.jl`
(upstream `test/runtests.jl`), `benchmarks/Geometry/minkowski_decomposition.{jl,out}` (`benchmarks.jl`,
`benchmark.out`); since consolidation step 5 the visualization is in `alcyon.Visualization`:
`src/Visualization/minkowski_decomposition.jl` (the data preparation of
`VisualizeDecomposition`), `ext/AlcyonGLMakieExt.jl` (its GLMakie figure) and
`scripts/Visualization/minkowski_decomposition_gui.jl` (`gui.jl`; was
`packages/Geometry/scripts/` in steps 3–4); `alcyon.Geometry.MinkowskiDecomposition` is a
deprecated alias module and `VisualizeDecomposition` a deprecated forwarding method. Its
`LICENSE`, `docs/` (the standalone Documenter config), `report/` and `presentations/` were kept in
`packages/Geometry/MinkowskiDecomposition/` until the clean-up of 2026, which removed them (not
Julia code); they remain in the history of the merged repository (tag `merged-layout`). Its
README is part of `docs/src/Geometry/index.md`.

- **Author:** İsmail Tapan
- **Supervisor:** Dr. Zafeirakis Zafeirakopoulos
- **Context:** Graduation project (Bitirme Projesi), Gebze Technical University, 2022–2023
- **Upstream:** https://gitlab.com/ismltpn/minkowski-decomposition
  (merged at upstream commit `d618c76`, 2023-03-08)
- **What it contains:** computation of all Minkowski decompositions of an integral
  polytope given as `Ax ≤ b` (`CalculateSummands`), chamber complex computation
  (`ChamberComplex`), visualization (`VisualizeDecomposition`), a GUI (`gui.jl`),
  benchmarks, tests, documentation, the project report and presentations.
- The full upstream commit history was kept in this repository through `git subtree`.
  To see it, run `git log fd40658^2` (the upstream side of the merge commit `fd40658`).

#### Third-party material of this component (in the history only since the clean-up of 2026)

- `report/src/` — Gebze Technical University thesis LaTeX template,
  © 2021 U. I. I. Derbashi.
- `presentations/*/src/gtu-presentation.sty` — GTU beamer presentation style from
  [zafeirakopoulos/gtu-presentation](https://github.com/zafeirakopoulos/gtu-presentation).
