# How this repository was merged

This document explains how the `merging` branch was put together from several
repositories, which decisions were made along the way, and how to check the result.
Who wrote what is recorded in [CREDITS.md](CREDITS.md).

`main` is untouched (still the initial commit). Nothing was pushed anywhere.

## Ground rules

- **Credit is kept.** Wherever upstream had git history, it was merged as history, so
  `git blame -C -C -C` shows the original authors of every line, and `git log` on the
  pre-merge path through the merge's second parent (`git log <merge>^2 -- <upstream path>`)
  shows the upstream commits. `git log --follow` stops at the subtree / prefixed merges, so on
  a merged file it shows only the commits after the merge. Every import is also described
  in [CREDITS.md](CREDITS.md).
- **Only Julia code is merged.** Non-Julia code (Python, JavaScript, Maple, LaTeX
  sources, papers, slides) was not merged. The two Maple packages were ported to Julia
  instead (see below).
- **Data goes in `data/`.** Datasets found in any source are gathered under `data/<source>/`,
  keeping their original relative paths.
- **Source code was not fixed.** Apart from the conflict resolutions and path changes
  listed below, upstream code is byte-identical to upstream. Bugs found while writing the
  tests are recorded as `@test_broken`, not fixed.

## Stages

1. **Merging** (steps 1–9 below): everything imported with history, conflicts resolved,
   data gathered in `data/`, Maple code ported. Imports first sat in `modules/`.
2. **Integration into `packages/`** (step 10): every import became a subpackage of
   `alcyon` under `packages/` (submodules, not standalone packages). This state is tagged
   **`merged-layout`**; the merge-integrity test checks file contents against that tag.
3. **Reorganization by mathematical concept** (see "Reorganization by mathematical
   concept"): code is regrouped by concept (cones, polynomials, algebraic numbers, …)
   instead of by origin.
4. **One module tree** (see the last section): `packages/` is dissolved; the module tree is
   replicated in `src/`, `test/`, `docs/src/`, `benchmarks/` and `scripts/`. The paths in the
   sections on the earlier stages are the paths of their time.

## Layout at `merged-layout`

| Path | Module | From |
|---|---|---|
| `src/`, `doc/`, `makeDocs.jl`, `Project.toml` | `alcyon` (core: Symbolics, Algebra, LinearAlgebra, Polyhedra, Combinatorics, Optimization, AI) | gitlab.com/alcyon-lab/alcyon.jl, all branches |
| `packages/Geometry/src/` | `alcyon.Geometry` (Point, Line, Vertex, Ray, Cone, Fan, Polyhedron, Polytope) | alcyon-lab `PO` restructuring, zafeirakopoulos/poga `po-expr` |
| `packages/Geometry/MinkowskiDecomposition/` | `alcyon.Geometry.MinkowskiDecomposition` | gitlab.com/ismltpn/minkowski-decomposition |
| `packages/Geometry/GFPolyhedraArithmetic/` | `alcyon.Geometry.GFPolyhedraArithmetic` | github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic |
| `packages/Geometry/PTOPO/` | `alcyon.Geometry.PTOPO` | Julia port of github.com/zafeirakopoulos/PTOPO (Maple) |
| `packages/LinearAlgebra/PolyhedralOmega/` | `alcyon.LinearAlgebra.POGA` | github.com/ismltpn/POGA `master` (absorbs the PO prototype) |
| `packages/LinearAlgebra/POGASymbolic/` | `alcyon.LinearAlgebra.POGASymbolic` | github.com/ismltpn/POGA `symbolic.jl` |
| `packages/SmithNormalForm/` | `alcyon.LinearAlgebra.SmithNormalForm` | vendored SmithNormalForm.jl (third party) |
| `packages/Algebra/Polynomials/{SLV,Milne}` | `alcyon.Algebra.Polynomials.{SLV,Milne}` | Julia ports of SLV and github.com/zafeirakopoulos/milne (Maple) |
| `packages/Algebra/Polynomials/RootIsolation/` | `alcyon.Algebra.Polynomials.RootIsolation` | github.com/hsabri75/rootisolation (Julia code) |
| `packages/Algebra/Polynomials/RootIsolationBranch/` | `alcyon.Algebra.Polynomials.RootIsolationBranch` | alcyon-lab `RootIsolation` branch |
| `packages/ComputationGraphs/CompGraphEditor/` | `alcyon.ComputationGraphs.CompGraphEditor` | alcyon-lab `ComputationGraphs` |
| `packages/Citation/` | `alcyon.Citation` | alcyon-lab `citation-project` |
| `packages/MathData/` | `alcyon.MathData` | new: interface to math-data |
| `ext/` | `AlcyonGLMakieExt`, `AlcyonGenieExt` | GLMakie visualization (Minkowski), Genie editor server |
| `data/` | | all data, see below |
| `test/` | | tests, see "Checking the merge" |

## Step by step

Merges happened in this order on the `merging` branch. Each one is its own merge commit,
and the commit message records the upstream URL, commit and any conflict resolution.

### 1. gitlab.com/ismltpn/minkowski-decomposition → `modules/MinkowskiDecomposition/`

`git subtree add` with the full history (48 commits, İsmail Tapan). No conflicts.

### 2. gitlab.com/alcyon-lab/alcyon.jl, branch `dev` → repository root

A first attempt used a tarball snapshot (`alcyon.jl-dev.tar`, still in the folder and
untracked). Once the repository could be cloned, that commit was replaced by a real
merge of `dev` with history (`--allow-unrelated-histories`). The `dev` tree is
byte-identical to the tarball. Conflicts: `README.md` and `.gitignore` (add/add)
were combined.

### 3. The other alcyon-lab branches

All branch tips are also kept as local branches `alcyon-lab/<name>`.

| Branch | Result |
|---|---|
| `master`, `devtools`, `ML-optimal-method`, `minkDecomp` | clean merges |
| `gizem` | `Project.toml` add/add conflict, identical apart from whitespace; kept ours |
| `ComputationGraphs` | the branch had turned the whole repo into a separate `CompGraphEditor` package (its own `Project.toml`/`README.md`). To keep both, the editor was moved to `modules/CompGraphEditor/` (Project.toml, README section, `src/`, `loaded/`). Its code uses paths relative to its own folder, which still hold |
| `citation-project` | combined `src/alcyon.jl` (all submodules plus `Citation`), `Project.toml` (+HTTP, JSON), `README.md` (+Citation section), `.gitignore`. Dropped its `Manifest.toml` (generated; `Manifest*.toml` is gitignored here) |
| `RootIsolation` | the branch deleted `src/alcyon.jl` (it was a thesis workspace); kept it. Dropped `.~lock.ds.json#` (a LibreOffice lock file). Its `results/` were later moved to `data/alcyon-lab-RootIsolation/results/` (references to them are only in commented-out code) |
| `PO` | the restructuring moved Geometry/Polyhedra into `packages/Geometry/src/` and LinearOptimization into `packages/Optimization/`, and deleted `src/alcyon.jl`. The moves were accepted (history follows the files). `src/alcyon.jl` was kept as the package entry point, and the includes in `src/alcyon.jl`, `src/Polyhedra.jl` and `src/Optimization.jl` were repointed to the moved files |

The root `Project.toml` also got the dependencies `src/` actually uses but never declared
(Flux, CDDLib, Polyhedra).

### 4. github.com/zafeirakopoulos/poga, branch `po-expr` → repository root

This repository shares Alcyon's history: it is the `PO` branch plus two commits by
İsmail Tapan. Normal merge, no conflicts. It brings a vendored copy of SmithNormalForm.jl
into `packages/SmithNormalForm/`.

### 5. github.com/ismltpn/POGA → `modules/POGA/` and `modules/POGA-symbolic/`

`git subtree add` of `master` and of `symbolic.jl`. The two branches are alternative
implementations (AbstractAlgebra.jl vs Symbolics.jl) that diverge, so they sit side by
side rather than being forced into one tree. (Consolidation removed the divergence; the
concept-placement pass merged them into one Polyhedral Omega, see below.)

### 6. github.com/hsabri75/rootisolation → `modules/RootIsolation/` + `data/rootisolation/`

The repository is 228 MB, mostly data. On a temporary clone, `git filter-branch
--index-filter` removed everything except `*.jl`, `Project.toml`, `README.md` and
`LICENSE*` from every commit (15 commits remain, all by h sabri). That history was then
merged with `git subtree add`. The data (`.pol`, `.dat`, `.json`, `.txt`; 29,100 files,
201 MB) was copied without history to `data/rootisolation/`, keeping paths. Plots, images,
PDFs and the shell/Python/notebook files were not merged. The scripts use paths relative
to the current directory, so run them from `data/rootisolation/`. Its four `.vscode/`
folders (editor settings) were dropped from `data/` in the clean-up of 2026 (they remain in the
history).

This is a newer, standalone version of the alcyon-lab `RootIsolation` branch (step 3).
Both are kept.

### 7. github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic → `modules/GFPolyhedraArithmetic/` + `data/GFPolyhedraArithmetic/`

The same Julia-only history filter as step 6 was applied to both branches. Then
`git subtree add` of `main` and `git subtree merge` of `Test`, which has newer work by
Betsani (clean merge). The data (LattE `.ine/.equ/.lat/.latte`, `.rat` generating
functions, CSVs, extension-less LattE examples) was copied to
`data/GFPolyhedraArithmetic/`, using the `Test` version where both branches have a file.
Three files that locate data via `@__DIR__` were repointed to `data/`:
`deprecated/LatteExamples.jl`, `Benchmarks/CubeBenchmarks.jl` and
`Benchmarks/run_cube_bench.jl`. Papers, slides and LaTeX were not merged.

### 8. github.com/zafeirakopoulos/math-data → `data/math-data/` (data only)

A Python/Django web application, so its code was not merged. Its data was copied from
`new-dev` (the default branch; `burcu`, `eray` and `sarisinan` have the same data):
DIMACS graph-colouring instances (`.col`) and their JSON conversions, the data-type
schema definitions (`.def`), and sample graph files.

### 9. Maple → Julia ports: SLV, Milne, PTOPO

The two Maple repositories were ported to Julia rather than merged as Maple:

- **SLV** (real algebraic numbers and real solving; the copy in PTOPO is the newer one,
  no author recorded in the sources). The port does exact arithmetic in plain Julia
  (`Rational{BigInt}`): polynomials, resultants, subresultants, Sturm–Habicht, `rootof`,
  `sign_at`, `compare`, `solve_1`, `solve_2`, `solve_h_2`.
- **Milne** (Zafeirakis Zafeirakopoulos): bivariate real root isolation through Milne's
  volume function. It reproduces the README example exactly.
- **PTOPO** (Christina Katsamaki): topology of parametric plane curves. Drawing returns
  data and SVG. The 3D features are not in the Maple source and were not ported.

The documentation pages (`doc/src/rootisolation.md`, `doc/src/curves.md`) list what differs
from the Maple code. Tests: SLV 107, Milne 26,
PTOPO 42, all passing.

### 10. Integration into `packages/` (tag `merged-layout`)

On request, the standalone packages from `modules/` became submodules of `alcyon` under
`packages/`, grouped by area (Geometry, LinearAlgebra, Algebra/Polynomials,
ComputationGraphs). Their dependencies moved into the root `Project.toml`. GLMakie and
Genie became package extensions in `ext/`, so `using alcyon` doesn't load them. All moves
used `git mv`, so `git blame -C -C -C` reaches the original commits (`git log --follow` goes
back only to the merge that brought a file in, see "Ground rules"). Integration edits are
marked with `alcyon integration` comments. Also in this stage:

- **Citation** became `packages/Citation` (`alcyon.Citation`).
- **MathData** (`packages/MathData`, new) is the interface from Alcyon to math-data:
  readers for its data formats and a client for its server API.
- **POGA and the PO prototype** were merged into one subpackage. The prototype script
  (`packages/LinearAlgebra/PolyhedralOmega.jl`, `types.jl`) was removed from the tree,
  and its 30 test cases became tests. POGA's Symbolics.jl variant stayed side by side
  (until the concept-placement pass).

### Not merged

| Repository | Why |
|---|---|
| github.com/alcyon-lab/GFofPolyhedra | no code or data (literature notes and Claude config only) |
| github.com/zafeirakopoulos/minkowski-decomposition | contains only a README |
| math-data application code | Python/Django, not Julia (its data **was** merged) |
| papers, slides, LaTeX, PDFs, plots in the above | not Julia, not data |

## Checking the merge

Run every check from the repository root. `test/jl.sh` runs Julia with a 6 GB memory cap
and the package depot inside the repository (`.julia-depot/`, gitignored):

```sh
test/jl.sh test/integrity/runtests.jl                  # the merge itself
test/jl.sh --project=. -e 'using Pkg; Pkg.test()'      # all functional tests
test/jl.sh --project=docs docs/make.jl                 # the documentation (Documenter + citations)
test/check_all.sh                                      # all of the above, stopping at the first failure
```

(Until the layout restructure of 2026 the documentation was `doc/`, built with
`test/jl.sh --project=doc doc/make.jl`.)

**Merge integrity** (`test/integrity/runtests.jl`, using only git and Test) checks that:

1. every imported upstream tip (17 of them) is an ancestor of HEAD, so history and
   authorship are kept;
2. every file each upstream branch or repository contributed is present at tag
   `merged-layout` with byte-identical content, following the documented moves. Every
   intentional difference is listed in a table with its reason, and stale entries fail
   the test;
3. all 30,525 data files in `data/` match the git blobs recorded from upstream
   (`test/integrity/data_manifest.tsv`; 30,529 until the clean-up of 2026 dropped four
   editor-settings files);
4. no conflict markers remain.

**Functional tests** exist for every component. Bugs in the original code are **not
fixed** by the merge; they are recorded as `@test_broken`, each with a comment, so the
suite shows the real state of the code. At `merged-layout`, `Pkg.test()` gave
**2029 pass, 131 broken, 0 fail**, and the integrity test gave **465 pass**. Oscar
(needed by XLVII-47's Minkowski code and some RootIsolation benchmarks) and GLMakie were
not installed: they are too heavy for the test machine. Those parts are recorded as not
run.

## Reproducing the environment

Packages were installed into a depot inside the repository so nothing is written
elsewhere:

```sh
export JULIA_DEPOT_PATH=$PWD/.julia-depot   # gitignored
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Tested with Julia 1.12.6.

## Reorganization by mathematical concept

After `merged-layout`, the code was regrouped by mathematical concept rather than by the
repository it came from, following a concept map of the whole code base. The merge-integrity
test keeps checking file contents against the `merged-layout` tag; git history (`git blame
-C -C -C`; `git log --follow` within this repository, up to the merge that brought the code in)
links each new file to its origin, because every move was done as a pure `git mv` commit
before the content changed.

### Decisions (the user's)

- **One subpackage layout for all**: `packages/<Concept>/<Concept>.jl` (module file),
  one `<topic>.jl` per sub-concept, nested `<Subconcept>/` folders with the same pattern,
  `test/`, and `scripts/`, `benchmarks/`, `data_generators/` for code the
  module never loads. No `src/` folders and no `Project.toml` inside `packages/`.
  Subpackages are submodules of `alcyon`, not standalone packages. `src/` holds only
  `src/alcyon.jl`.
- **Cones**: one `PolyhedralCone` type with everything about cones.
- **Symbolic values**: a new `alcyon.Symbolic` subpackage, without redefining operators
  on Base types.
- **Polynomials**: Alcyon's own polynomial types, used by all Alcyon code, with Nemo and
  AbstractAlgebra as the backend.
- **Algebraic numbers, continued fractions, intervals**: a new `alcyon.Arithmetic`.
- **Algebraic structures** (`Structures.jl`, `Symbols.jl`): kept as they are, as wrappers
  for Nemo's structures, with an extension point for own implementations later.
- **Polytopes and polyhedra**: Alcyon's own types, with Polyhedra.jl and CDDLib as the
  backend.
- **Curves**: a nested `alcyon.Geometry.Curves` with `ParametricCurves.jl` (PTOPO =
  parametric curve topology) and a placeholder `ImplicitCurves.jl` for implicitization.
- **Visualization**: one `alcyon.Visualization` module for all drawing, with heavy
  backends (GLMakie) as package extensions.
- **Citation**: a submodule, with its three bugs fixed.

### Steps

Each step is a few commits: pure renames first, then content, then docs. Bugs in the
original code that the consolidation fixed were switched from `@test_broken` to `@test`
with a comment naming the step, so the "broken" count drops as the steps go.

| Step | What | Tests after (pass / broken) |
|---|---|---|
| `merged-layout` | starting point | 2029 / 131 |
| Citation fixes (`2e71ce6e`) | regex boundary, every `cite` on a line, per-cite replacement | 2032 / 128 |
| 1 (`86540e0b`–`d27d1d9a`) | `alcyon.Symbolic` (POGA's `Value` without type piracy; Piecewise and Gizem Sungu's structures merged); `Geometry/cones.jl` with `PolyhedralCone` and `Ray` (POGA's cone + Alcyon's properties and H-representation; elimination, fundamental parallelepiped, generating function, signed combinations, substitution); Polyhedral Omega as a function of `alcyon.LinearAlgebra` (which also solves the `POGA` module-name problem); POGASymbolic on the shared cones | 2252 / 110 |
| 2 (`3de29b46`–`109f1f08`) | `alcyon.Algebra` as Nemo wrappers (Operation/Semigroup/Monoid/Group now constructible); own `UnivariatePolynomial` / `MultivariatePolynomial` types (dense/sparse, Nemo or AbstractAlgebra backend, per-ring variables instead of SLV's global registry); `alcyon.Arithmetic` (RootOf, continued fractions, intervals, number helpers); the two byte-identical RootIsolation copies collapsed; Descartes, Sturm, Vincent, bivariate and Milne as algorithm files on the same polynomial type; `alcyon.LinearAlgebra` out of `src/` (no more shadowing of Base `Matrix`/`Vector`; `LinearSystem` constructible and solved by Polyhedral Omega) | 2304 / 32 |
| 3 (`5224f78b`–`18ee0c90`) | own `Polyhedron`/`Polytope` on a Polyhedra.jl backend (H/V conversion, faces, containment, Minkowski sum); `PolyhedralFan` and a real `normal_fan`; Minkowski decomposition and chamber complex as algorithm files (the `tol` bug that broke every `CalculateSummands` call fixed); XLVII-47's Oscar versions kept in `Geometry/alternatives/`, never loaded; curves split out of PTOPO; `alcyon.Polyhedra` as a compatibility module | 2449 / 15 |
| 4 (`3d1f6172`–`8cbdbdd4`) | `mgcd`, `content(p, v)`, `normalize` moved to Polynomials; `alcyon.Geometry.Curves` (`ParametricCurves.jl` = PTOPO, `ImplicitCurves.jl` placeholder); one `RationalGeneratingFunction` type (Laurent exponents, exact evaluation with limits at single-term poles, conversions to POGA's fraction, POGASymbolic's expression and LattE strings) used by cones, Polyhedral Omega and the LattE parser; sparse interpolation (Berlekamp–Massey, Ben-Or–Tiwari, Hankel determinants) in Polynomials; `alcyon.Combinatorics` with Brion-style generating functions and lattice-point counting; GFPolyhedraArithmetic's historical code in `Combinatorics/archive/` | 2783 / 13 |
| 5 (`ba48149e`–`9b5ce0fb`) | `alcyon.Visualization` (backend-agnostic drawing data + SVG for curves, points, rays, cones, polytopes, fans and Minkowski decompositions; GLMakie as an extension); `alcyon.AI` out of `src/` (Autoencoder and jin Hussein's method-selection network ported to the current Flux API); `alcyon.Optimization` out of `src/`; Citation, MathData, ComputationGraphs (web assets in `assets/`) and SmithNormalForm (now under LinearAlgebra) on the standard layout; root-level leftovers removed or filed under `scripts/`; `test/layout.jl` enforces the layout | 3132 / 13 |
| 6, docs (`b3041bcf`–`b7d76fe8`) | documentation build fixed (`doc/make.jl`, `doc/Project.toml`, root `makeDocs.jl` as entry point); one Documenter page per concept, written from the subpackage READMEs, which were then removed (`test/layout.jl` forbids README files under `packages/`); docstrings for every exported name (`checkdocs = :exports`); citations: `cite("DBLP:…")` calls in the implementing functions (27 calls, 11 papers, each verified against its DBLP record), a scanner in `alcyon.Citation` that attributes citations to functions, a bibliography and a "citations by function" page through DocumenterCitations; `test/check_all.sh` | 3165 / 13 |
| concept-placement pass (`06ba922f`–) | functions and files moved to the concept they belong to (see "Concept-placement pass" below): Polyhedral Omega split between Geometry (cone steps) and Combinatorics (the algorithm), POGASymbolic merged into it; Brion and lattice points in Geometry; polynomial, arithmetic, exact-linear-algebra and symbolic helpers deduplicated in their concepts; `test/core/` moved into the packages | 3310 / 14 |

The five Polyhedral Omega prototype cases that do not match POGA's cone list (11, 12, 14,
18, 21) turned out to be *equivalent* decompositions: their generating functions agree
(checked by exact evaluation). The cone comparison stays `@test_broken`; the equivalence
is tested.

### Documentation and citations

`test/jl.sh --project=doc doc/make.jl` builds the site into `doc/build/` (gitignored):
Home, one page per concept, Deprecated aliases, Credits and this file (copied in at build
time), References (the bibliography) and Citations by function (generated). Build result:
22 pages, 0 errors, 0 warnings.

Citations work through `alcyon.Citation` (Abdullah Küsgülü's module, bugs fixed) together
with DocumenterCitations: a function cites a paper with `cite("DBLP:key")` in its body (a
no-op unless citations are enabled); at build time `doc/citations.jl` parses the sources,
attributes every `cite` to its enclosing function, fetches missing BibTeX entries into
`doc/src/refs.bib` (committed, so the build works offline), and links each citing
function to its references. Cited: Polyhedral Omega (Breuer–Zafeirakopoulos 2015; the
2024 Julia package paper), PTOPO (Katsamaki–Rouillier–Tsigaridas–Zafeirakopoulos 2020,
2023), proper reparametrization (Pérez-Díaz 2006), Milne's volume function (Briand–Rosas
2009), VAS root isolation (Akritas–Strzeboński–Vigklas 2007), Descartes-rule isolation
(Collins–Akritas 1976), Ben-Or–Tiwari 1988 and Berlekamp–Massey (Massey 1969). Not cited,
because they are not in DBLP: the Minkowski-summands paper the thesis builds on
(Emiris–Karasoulou–Tzanaki–Zafeirakopoulos, EuroCG 2016), Milne 1992, Sturm, Vincent
1836, Brion 1988. Note: dblp.org answers automated clients from this machine with an
anti-bot challenge, so the entries were fetched from DBLP's SPARQL endpoint instead;
`Citation.resolve_queries` (which uses the search API) will not work here until that
changes.

### Concept-placement pass

After the documentation step, a read-only audit checked every function and file against the
concept principle (a function lives with the concept it is about; files and tests are named
by concept, not by origin). Its proposals (`clear`, `judgment_calls` with a recommended
target, `rejected`; the temporary file `reorg/placement-audit.json`, kept in the history:
`git show a434b334:reorg/placement-audit.json`) were applied in small commits
(`snapshot-placement-start..`; pure `git mv` commits before content changes; every moved
function carries a "from …, original author …" comment; CREDITS.md, section "Reorganized
(concept-placement pass, 2026)", lists the moves).

The user's decisions:

1. **Polyhedral Omega split by concept**: `MacmahonLifting` (and the elimination, already
   there) are functions on cones, in `Geometry/cones.jl`; the solving algorithm
   (`PolyhedralOmega`, `polyhedral_omega`, the method `solve(::LinearSystem{ZZ,NN})`) is
   `packages/Combinatorics/polyhedral_omega.jl` (with `LICENSE.POGA`, its scripts and tests).
   `alcyon.LinearAlgebra` keeps `LinearSystem` and the generic `solve`; it no longer needs the
   cones, so it now loads before Geometry and includes SmithNormalForm itself.
2. **POGASymbolic merged** into the one Polyhedral Omega: `output = :fraction / :string /
   :generating_function / :symbolics`; the Symbolics.jl output is a conversion of the
   `RationalGeneratingFunction` (`CallableRationalFunction`, now in `Algebra/rational_functions.jl`);
   the `Num` substitution is in `cones.jl`. Its tests run unchanged through the alias.
3. **Brion and lattice points in Geometry**: `generating_function(P::Polytope)`,
   `hypercube_*`, `lattice_points`, `count_lattice_points` (also of a generating function) in
   `Geometry/lattice_points.jl`, `tangent_cones` in `Geometry/polytopes.jl`; the simplification
   by sparse interpolation (`count_monomials`, `laurent_polynomial`, `native_simplify_count`,
   `load_rat_blackbox`) in `Algebra/rational_function_simplification.jl`; LattE I/O stays in
   `Combinatorics/latte.jl` (with `latte_string`). Combinatorics re-exports the moved names.
4. All `clear` proposals and the `judgment_calls` with their recommended targets, except the
   ones below. Also rejected by the user during the pass: splitting `MathData/MathData.jl` and
   `ComputationGraphs/graphs.jl` into topic files.

What moved, by area (one line each; details in the commit messages):

- **Polynomials / root isolation**: `root_bounds.jl` (one copy of the Cauchy/Kioustelidis
  bounds; `RootIsolation.PolynomialUtility` is a compatibility module); `normalize(::UnivariatePolynomial)`
  for Arithmetic's `_uprim`; `PRS.Var` by `sign_variations`, `per` into PRS; square-free parts,
  `reversal` from Polynomials; `bivariate.jl` → `real_solving.jl` (with `solve_1`);
  `sparse_determinants.jl` → `determinants.jl` (with `bareiss_det`; MatrixBOT's interpolation
  copies unified); `linear_recurrences.jl` (Berlekamp–Massey); `numerical_roots.jl`
  (`complex_roots`); the PTOPO helpers `normalize_fraction`, `mobius_substitution`; `QQRat` in
  `Algebra/symbols.jl`; `backend`/`base_ring` in `rings.jl`.
- **Arithmetic**: one continued-fraction expansion of algebraic numbers; `sort_algebraic`,
  `refine!(a; width)`; `primitive_integer_vector` (the primitive integer vector of Geometry and
  Combinatorics).
- **LinearAlgebra**: `exact_linear_algebra.jl` (`_exact`, `_exact_matrix`, `_rank` from cones.jl).
- **Geometry**: `MacmahonLifting`, `cone_generating_functions` (the one cone loop of Polyhedral
  Omega, four copies before), the Polyhedra.jl cone helpers in `cones.jl`; `type_cones.jl` (the
  type cones of both Minkowski algorithms); the integral facet system and
  `BuildPolyhedraPolytope` as polyhedra operations; one point concept in `points.jl`
  (`AbstractPoint`, `Point`, `Vertex`); `complexes.jl` (`AbstractComplex`,
  `AbstractPolyhedralComplex`, from Combinatorics and fans.jl); `box(lo, hi)`; stale imports
  removed; Curves: `point_at(c, t)` public, `QQ` only in the PTOPO alias.
- **Combinatorics**: Polyhedral Omega (above); `parse_rat`/`parse_monomial` into the
  GFPolyhedraArithmetic alias module; `common_denominator` replaces the SolidPartitionsOnCube
  script's hand-written evaluation and hard-coded denominator.
- **Symbolic**: `gizem.jl`/`gizem_demo.jl` → `test/expressions.jl`, `test/piecewise.jl`,
  `scripts/piecewise_demo.jl`; `putUniqElement` into `Piecewise.jl` (`Util.jl` removed);
  `createCaseValue`; the expression arithmetic into `Expressions.jl`.
- **Tools**: Citation split into `dblp.jl` (with the SPARQL client of `doc/citations.jl`) and
  `sources.jl`; one module walk in `doc/citations.jl`; `draw_graph` (dead) removed from
  ComputationGraphs; `AI/ml_optimal_method.jl` → `method_selection.jl`; Visualization's
  `point_style` (one colour/marker table for SVG and GLMakie).
- **Tests**: `test/core/` is gone: its concept tests are in `packages/<X>/test/`
  (LinearAlgebra `matrices.jl`/`linear_systems.jl`, Algebra `structures.jl`/`backends.jl`,
  Geometry `points.jl`/`lines.jl`/`compat.jl`, Symbolic `piecewise.jl`), `test/toplevel.jl` keeps
  the top-level checks, and `test/layout.jl` now forbids concept tests in the root `test/`;
  `gfpolyhedraarithmetic.jl` → `Combinatorics/test/compat.jl`; the duplicate
  CombinationOfCones tests of POGA merged into `Geometry/test/cones.jl`; POGASymbolic's
  `snf_errors.jl` became a `@test_broken` (SmithNormalForm on a Rational matrix) and a passing
  test (the cone's fundamental parallelepiped, fixed in step 1).

New deprecated bindings (each tested): `alcyon.LinearAlgebra.{PolyhedralOmega,
polyhedral_omega, MacmahonLifting, POGA, POGASymbolic}`, `alcyon.SmithNormalForm`,
`alcyon.Algebra.{count_lattice_points, latte_string}`, the Combinatorics re-exports of the
Geometry/Algebra names, `RootIsolation.PolynomialUtility`, `Arithmetic.{signCount,
serializeVector}`, `Geometry.mgcd`, `Geometry.PTOPO.QQ`, `Combinatorics.{AbstractComplex,
PolyhedralComplex}`, `Symbolic.createValue`.

Choices between conflicting proposals: the black-box simplification went to J3's own Algebra
topic file (C28 proposed a section of `rational_functions.jl`, J36 Combinatorics); the exact
rational linear algebra to LinearAlgebra (J15/J40; possible once LinearAlgebra loads before
Geometry) rather than a Geometry-internal file (J12); the primitive integer vector to
Arithmetic as a public function (J16/J40) rather than staying private in `cones.jl` (C27/C41);
`count_lattice_points(f)` next to `count_lattice_points(P)` in Geometry (J43 proposed
Combinatorics, where that function no longer is); `_homsubs` as `mobius_substitution` on
multivariate polynomials with a univariate method (J25 with J42); `_phi_at` as `point_at` (J27,
J48; not an `evaluate` method).

Not applied: the split of `ParametricCurves.jl` into curve and topology files (the user's
earlier layout stands); moving Polyhedral Omega and POGASymbolic as a whole into Combinatorics
(J11, J41: replaced by decision 1); LattE "Option B" (J28: replaced by decision 3); moving
`substitute_entry` to Symbolic (J19: contradicts decision 2); the MathData and
ComputationGraphs splits (J37, J38: rejected by the user); the unification of Algebra's
`_exact_entry` with the LinearAlgebra helpers (J15, item 1: Algebra loads first).

Result (`test/check_all.sh`): integrity 465; root suite 3310 pass / 14 broken / 0 fail /
0 error (from 3165 / 13: new tests for the moved and new functions; the one new broken test
is SmithNormalForm on a Rational matrix, a bug of the vendored package kept as a record);
alternatives 38 / 5; docs build 0 errors, 0 warnings.

### Clean-up and the alternative Minkowski methods

The user's decisions (2026-11-21): what is neither Julia code nor in use is removed (it stays in
the history, e.g. at tag `merged-layout`); alcyon is one package, with one `Project.toml` and one
`LICENSE`, both at the root; XLVII-47's alternative Minkowski code becomes part of
`alcyon.Geometry`.

Phase 1, clean-up:

- removed `packages/Geometry/MinkowskiDecomposition/` (the standalone `docs/` with a generated
  `docs/build/`, `report/`, `presentations/`, `.gitignore`, `.gitkeep`, and a `LICENSE` with the
  GPL-3.0 text of the root `LICENSE`), `packages/Combinatorics/archive/` (32 files of
  GFPolyhedraArithmetic's historical code, never loaded) and the four `.vscode/` folders of
  `data/rootisolation/` (their rows left `test/integrity/data_manifest.tsv`: 30,525 data files);
- `archive/deprecated/Project.toml` was the environment of the benchmarks in
  `packages/Combinatorics/benchmarks/`: BenchmarkTools and DataFrames became dependencies of
  alcyon (Primes already was), and the benchmarks run with `--project=.`;
- the licence files below `packages/` (`LICENSE.POGA`, `SmithNormalForm/LICENSE.md`) were
  removed; the root `LICENSE` is unchanged, and the licence remarks in file headers and pages
  were reduced to provenance and author credit (CREDITS.md keeps every author);
- `test/layout.jl` forbids `*.toml`, `.gitignore`, `.gitkeep`, `.vscode/`, `docs/build/` and
  `LICENSE*` below `packages/`, `ext/`, `src/`, and any tracked `LICENSE*` file but the root one;
  `archive/` is no longer an unloaded folder of the layout;
- the vendored SmithNormalForm is marked as scheduled for removal (README, docs, ToDo.md).

Phase 2, XLVII-47's alternatives (`packages/Geometry/alternatives/`, not loaded until then:
Oscar, type piracy, removed AbstractAlgebra API) are ported into
`packages/Geometry/minkowski_alternatives.jl` (`MinkowskiDecomposition.jl` moved there with
`git mv`, the other two merged into it) as alternative methods next to the defaults:
`minkowski_decomposition(P; method = :type_cone | :normal_fan | :chamber)` (also of
`indecomposable_summands`, `isdecomposable`, `CalculateSummands`) and
`chamber_complex(A; method = :walk | :subsets)`. Oscar's normal fan is replaced by alcyon's
`normal_fan` (every cone of the fan as an intersection of maximal cones), the polynomial ring
of the relations by coefficient vectors, Bijections.jl and Combinatorics.jl by row indices and
`IterTools.subsets`, AbstractAlgebra's kernel by `nullspacex`; the pirated `Base.issubset` and
the `last` shadowing `Base.last` are private helpers. No new dependency. Its tests moved
(`git mv`) to `packages/Geometry/test/minkowski_alternatives.jl` and run in the root suite: the 5
former `@test_broken` (Oscar, the issubset ambiguity, `last`, `ChamberComplex(A)`, `printf`) are
real tests, and every method is cross-checked with the default on the Minkowski test polytopes
(the same indecomposable summands up to translation, and decompositions that sum to P); the
top-dimensional cells of `:subsets` are the chambers of the walk projected onto ker(Aᵀ). The
10-dimensional test polytope and a pentagon's chamber complex, too slow for the suite, are in
`packages/Geometry/benchmarks/minkowski_methods.jl`. The separate suite and its environment are
gone: `test/check_all.sh` runs three checks.

Result (`test/check_all.sh`, three checks): integrity 465; root suite 3428 pass / 14 broken /
0 fail / 0 error (from 3310 / 14: -4 for the layout checks of the removed LaTeX `src/` folders
of MinkowskiDecomposition, +1 for the new package / editor / licence file check, -2 for the
removed checks of separate suites, +123 for `minkowski_alternatives.jl`); docs build 0 errors,
0 warnings. The separate alternatives suite (38 / 5) no longer exists.

Afterwards `minkowski_alternatives.jl` was folded into the concept files (alcyon organizes code
by concept; the methods are chosen by the `method` keyword) and removed: the type cone from the
normal fan and `_type_cone_by` into `type_cones.jl`, next to `BuildUAb`; U(A), the basis cones,
the chamber of b (used by the `:chamber` method) and the chamber complex by subsets into
`chamber_complex.jl`, next to the walk; the generic helpers on Polyhedra.jl polyhedra into
`cones.jl`; the `_xlvii_` helpers renamed by concept. The chamber complex is its own topic,
loaded before the type cones (`chamber_complex.jl`, `type_cones.jl`,
`minkowski_decomposition.jl`). The test file became `packages/Geometry/test/chamber_complex.jl`
(`git mv`), with the chamber complex testset of `test/minkowski_decomposition.jl`; its Minkowski
decomposition testset moved to `test/minkowski_decomposition.jl`.

### Result

`src/` contains only `alcyon.jl`. `packages/` contains one folder per concept, each on the
standard layout: AI, Algebra (with Polynomials and Polynomials/RootIsolation), Arithmetic,
Citation, Combinatorics, ComputationGraphs, Geometry (with Curves; until the clean-up of 2026
also `alternatives/` for XLVII-47's code that needed Oscar), LinearAlgebra (with SmithNormalForm), MathData,
Optimization, Symbolic, Visualization. `ext/` holds the GLMakie and Genie extensions.

Old module paths keep working through deprecated alias modules (`alcyon.Polyhedra`,
`alcyon.Symbolics`, `Geometry.PTOPO`, `Geometry.MinkowskiDecomposition`,
`Geometry.GFPolyhedraArithmetic`, `LinearAlgebra.POGA`, `LinearAlgebra.POGASymbolic`, `Polynomials.SLV`,
`Polynomials.Milne`, `Polynomials.RootIsolationBranch`); the root README lists them.

From `merged-layout` to the end of step 5 the suite went from 2029 passing / 131 broken
to 3165 passing / 13 broken (after the docs step), with 0 failures throughout: 118 recorded bugs in the original
code were fixed during consolidation (each one named in the commit messages and in the
tests' "fixed in consolidation step N" comments), and the rest of the growth is new tests
for the consolidated APIs. The remaining 13 broken tests are documented limitations
(e.g. `isforward` of the zero ray, `primitive` of non-integral rational rays, parts of
the alternative implementations that need Oscar).


## One module tree: src/, test/, docs/, benchmarks/, scripts/

The last restructure (2026, the user's decision) dissolved `packages/`. Until then every
module was a folder `packages/<Concept>/` with its module file, topic files, nested modules,
`test/`, `scripts/`, `benchmarks/` (and `data_generators/` for RootIsolation), and `src/` held
only `src/alcyon.jl`. Now the module tree is replicated in top-level folders, each holding one
kind of file:

| Was | Now |
|---|---|
| `packages/<M>/<M>.jl`, topic files, nested `<Sub>/<Sub>.jl` | `src/<M>/...` (module path = folder: `src/A/B` is `alcyon.A.B`) |
| `packages/<M>/test/*` (nested modules likewise) | `test/<M>/*`, e.g. `test/Algebra/Polynomials/RootIsolation/` |
| `packages/<M>/benchmarks/*`, `packages/<M>/scripts/*` | `benchmarks/<M>/*`, `scripts/<M>/*` |
| RootIsolation's `data_generators/`, `data_generators/branch/` | `data/rootisolation/generators/`, `data/alcyon-lab-RootIsolation/generators/` (next to the data they produce) |
| `doc/`, `doc/src/<concept>.md` | `docs/`, `docs/src/<M>/index.md` (e.g. `docs/src/Geometry/Curves/index.md`), plus `docs/src/user-guide/` and `docs/src/developer-guide/` |
| `scripts/SolidPartitionsOnCube/` (Combinatorics) | `scripts/Combinatorics/solid_partitions_on_cube/` (only module folders are CamelCase) |

Commits:

1. `7816830a`: the moves, pure `git mv` (201 files, no content change), so that
   `git blame -C -C -C` keeps the history of every file (and `git log --follow` its history
   in this repository).
2. `d3f2273a`: the paths: `src/alcyon.jl` includes `src/<M>/<M>.jl`; `test/runtests.jl` runs
   `test/<M>/runtests.jl`, each in a fresh module; `test/layout.jl` checks the new standard
   (`test/`, `docs/src/`, `benchmarks/`, `scripts/` mirror `src/`: a CamelCase folder there is
   a module folder of `src/`, lowercase folders are auxiliary folders inside module folders;
   every module has `test/<M>/runtests.jl`; no `packages/` or `doc/`; the bans on package,
   editor and licence files below `src/` and `ext/` kept); the relative paths of tests,
   benchmarks, scripts and dataset generators; `docs/citations.jl` scans `src/`; path mentions
   in comments and docstrings (mentions of paths that no longer existed are history and stay).
3. `f3f3bee5`: the chamber complex defines the chamber of b itself. Its walk used to compute
   each chamber with `BuildCleanUAb` of `type_cones.jl`; now `chamber_complex.jl` holds U(A)
   (`BuildUACone` and its helpers), the chamber of b (`_chamber_of`, from the vertices of
   `{x : A x ≤ b}`, İsmail Tapan's algorithm of `BuildUAb`, or as the intersection of the basis
   cones containing b, XLVII-47's, which give the same cone: tested on 7 polytopes) and the walk,
   and `type_cones.jl` defines `BuildUAb` and `BuildCleanUAb` through it (same public names; a
   test checks that `chamber_complex.jl` calls nothing of `type_cones.jl` or
   `minkowski_decomposition.jl`).
4. `bf5a2525`: docstrings for the 16 citing functions that had none (the sparse interpolation
   of GFPolyhedraArithmetic, four functions of the PTOPO port), so that their references appear
   in the API.
5. `8a8cf38b`: the documentation: a user guide (getting started, the modules, the deprecated
   aliases) and a developer guide (contributor guidelines, testing, documentation and
   citations, credits, this page, the ToDo list, generated from `ToDo.md` like the credits),
   one page per module under `docs/src/<M>/`.
6. `5a8d8b35` and the commit of this section: README, CREDITS, ToDo and this file.

`test/check_all.sh` after the restructure: integrity 465 pass (unchanged: it compares with the
`merged-layout` tag, not with HEAD, and the data manifest checks only the listed upstream files);
root suite **3564 pass, 16 broken, 0 fail** (before: 3510 / 16; +9 from the rewritten layout
test and the check of `src/` in `toplevel.jl`, +45 from the tests of the chamber of b);
documentation 0 errors, 0 warnings.

## Polyhedral Omega as `solve`; integer optimization (2026)

The user's decisions (2026-11-22): the upstream package names POGA and POGASymbolic leave the
API (the algorithm stays; provenance and credit stay, in CREDITS.md, here and in the code
comments, which name "İsmail Tapan's Polyhedral Omega implementation
(github.com/ismltpn/POGA)"); Polyhedral Omega is a `solve` on a `LinearSystem{ZZ,NN}`; its
variant with an objective function is optimization and belongs to `alcyon.Optimization`.

- **`solve(S::LinearSystem{ZZ,NN}; output = :generating_function)`** (alcyon.Combinatorics,
  `src/Combinatorics/polyhedral_omega.jl`, a method of `alcyon.LinearAlgebra.solve`, exported
  by Combinatorics): `output` is `:generating_function` (default, a
  `RationalGeneratingFunction` in `x1, …, xn`), `:fraction`, `:string`, `:symbolics` (a
  `CallableRationalFunction` in `x[1:n]`; before, `x[1:n+m]`) or `:cones` (the NamedTuple
  `(cones, fpps)`). Equations (`S.e[i]`) are two inequalities, as before. The algorithm is the
  internal `_polyhedral_omega(A, b; output)`. **Changed return value**: `solve(S)` returned
  `(cones, fpps, r)` with `r` an AbstractAlgebra fraction; it now returns the generating
  function (the old parts are `output = :cones` and `output = :fraction`). There is no `solve`
  on bare matrices.
- **`solve(S::LinearSystem{ZZ,NN}, f, values; output)`** (alcyon.Optimization, new topic file
  `src/Optimization/integer_optimization.jl`): the former `PolyhedralOmega(A, b, f, values)` /
  `polyhedral_omega(A, b, f, values)`, for each `v` in `values` the generating function
  `Σ_x x^x · x_(n+1)^(f·x + v)` of the solutions (the level sets of `f·x`), the elimination done
  once with the symbolic apex entry `α`. The MacMahon lifting with an objective row stays in
  `Geometry/cones.jl` (a cone operation). The empty placeholder
  `src/Optimization/linear_optimization.jl` was removed (the module now has content; linear
  optimization is listed in ToDo.md).
- **Removed, without deprecated aliases**: `alcyon.Combinatorics.PolyhedralOmega` and
  `polyhedral_omega` (and their `alcyon.LinearAlgebra` bindings), the alias modules
  `alcyon.LinearAlgebra.POGA` and `alcyon.LinearAlgebra.POGASymbolic` (with `Cone`), the
  keywords `rf_as_string` and `as_generating_function`, and the compatibility wrappers
  `ComputeRationalFunction` / `ComputeRationalFunctionStr` of alcyon.Geometry (they only
  reproduced the upstream API: `to_fraction`, `to_expression`, `expression_string` of
  `generating_function(cone, fpp)`). Renamed: `alcyon.Algebra.poga_string` →
  `expression_string`. Kept: `alcyon.LinearAlgebra.MacmahonLifting` (a deprecated path of the
  concept-placement pass, not an upstream name) and `MacmahonLifting`'s keyword form (used by
  the integer optimization). `docs/src/user-guide/deprecated.md` lists the removed names with
  their replacements ("Removed names").
- **Tests**: the alias tests are gone; every other check calls `solve`:
  `test/Combinatorics/polyhedral_omega.jl` and `polyhedral_omega_symbolics.jl` (rewritten on
  alcyon's API), the testsets with an objective moved to the new
  `test/Optimization/integer_optimization.jl`; `test/Geometry/cones.jl` and
  `test/Algebra/rational_functions.jl` use the conversions instead of the wrappers;
  `test/LinearAlgebra/linear_systems.jl` checks the new return value and the three methods of
  `solve`; `test/Optimization/runtests.jl` checks the module (no longer an empty skeleton).
- **A symbolic right-hand side** (added afterwards, at the user's request): the removed
  `PolyhedralOmega(A, b)` had accepted `Value` matrices, but a symbol in `b` failed at the
  first elimination step (comparing a symbolic `Value` throws); only the objective shift `α`
  worked, because its coordinate is never eliminated. `solve(S::LinearSystem{Symbolic{ZZ},NN},
  values; output)` (new tag `alcyon.Algebra.Symbolic{ZZ}`) eliminates once, keeping both
  branches of a step whose apex sign is symbolic, each guarded by its condition
  (`alcyon.Geometry.parametric_eliminate_coordinates`, `ParametricCombinationOfCones`,
  `substitute_combination`; the apex entries kept in the affine normal form
  `alcyon.Symbolic.affine_simplify`). Tested against the numeric `solve` on grids of values of
  both signs (`test/Combinatorics/polyhedral_omega_parametric.jl`, since the next section
  `test/LinearAlgebra/`).
- The example scripts `scripts/Combinatorics/polyhedral_omega_*.jl` use
  `solve(LinearSystem{ZZ,NN}(A, b); output)` (parsed and run once without their `@benchmark`
  sections and without Birkhoff (4)); the file names keep the algorithm's name.

Result (`test/check_all.sh`): integrity 465 pass (unchanged); root suite **3593 pass, 15
broken, 0 fail, 0 error** (before: 3586 / 15; +7: `test/Combinatorics/polyhedral_omega.jl`
63 → 61 (alias checks removed, the objective testsets moved out, new checks of the outputs of
`solve`), `polyhedral_omega_symbolics.jl` 38 → 32 (alias and keyword checks removed, the
objective checks moved out), `test/Optimization/` 4 → 20, `toplevel.jl` −3 (the alias module
`LinearAlgebra.POGA`), `linear_systems.jl` +2); documentation 0 errors, 0 warnings.

## Polyhedral Omega in LinearAlgebra; symbolic right-hand sides (2026)

The user's decisions (2026-11-22, after the previous section):

- **Polyhedral Omega solves a linear (Diophantine) system, so it is in alcyon.LinearAlgebra.**
  `src/Combinatorics/polyhedral_omega.jl` moved with `git mv` to
  `src/LinearAlgebra/polyhedral_omega.jl`, its tests (`polyhedral_omega*.jl`,
  `prototype_cases.jl`) to `test/LinearAlgebra/`, its example scripts to `scripts/LinearAlgebra/`,
  its documentation section to `docs/src/LinearAlgebra/index.md`. LinearAlgebra is loaded
  before alcyon.Geometry (the cones use its Smith normal form), so the file is the module's
  second loading stage, `LinearAlgebra._load_polyhedral_omega()`, called by `src/alcyon.jl`
  after Geometry (the pattern of `Polynomials._load_root_isolation()`). `solve` is exported by
  alcyon.LinearAlgebra and alcyon; `alcyon.Combinatorics.solve` no longer exists (listed in
  "Removed names"). The deprecated binding `alcyon.LinearAlgebra.MacmahonLifting` is the
  import of the moved file.
- **The coefficient tag is `alcyon.Algebra.Symbolic{D}`** (`Symbolic{ZZ}`, and `Symbolic{QQ}`,
  `Symbolic{RR}`, `Symbolic{AA}`, ... without algorithms yet), replacing `SymbolicZZ`. It is
  public, not exported: `alcyon.Symbolic` is the module of symbolic values. New tag `AA`, the
  algebraic numbers (backend Nemo's `QQBarField()`; public, not exported, as `AA` is a common
  alias of AbstractAlgebra).
- **Integer optimization with a symbolic right-hand side**:
  `solve(S::LinearSystem{Symbolic{ZZ},NN}, f, values; shift = :α)` (alcyon.Optimization); each
  assignment gives the parameters of `b` and, optionally, the shift `α` (0 by default). The
  shift is a parameter of a coordinate that is never eliminated, so it needs no guards.
- **The guards are checked for consistency**: Fourier–Motzkin elimination, exact over the
  rationals with strict and non-strict rows, is a method of alcyon.Geometry
  (`src/Geometry/fourier_motzkin.jl`: `fourier_motzkin`, `fourier_motzkin_feasible`);
  `consistent_guards` (cones.jl) turns the guards into a linear system
  (`alcyon.Symbolic.affine_form`). `parametric_eliminate_coordinates` drops the branches whose
  guards no values satisfy, and a condition implied by the guards decides the branch without a
  new guard. The check is over the rationals, a relaxation of integer parameters: a guard set
  such as `-1 < t < 0` is kept (no branch is ever wrongly dropped).

## The module alcyon.Symbolic dissolved (2026)

The user's decisions (2026-11-23): symbolic types and methods go to the modules of their
concepts, and `Symbolic{D}` with its arithmetic to alcyon.Arithmetic.

- **`Value` merged with `Symbolic{D}`**: `src/Symbolic/value.jl` moved with `git mv` to
  `src/Arithmetic/symbolic.jl`. İsmail Tapan's `Value` is now the struct
  `alcyon.Arithmetic.Symbolic{D}` (fields `val`, `free`, `bound` as before), an element of the
  domain `D` with symbols. Arithmetic is defined within one domain (the domain is a tag, not
  checked), `Symbolic{D}(v)` changes the domain. The domain tag `alcyon.Algebra.Symbolic{D}`
  of the previous section is gone: `LinearSystem{Symbolic{ZZ},NN}` uses this type. The cones of
  Polyhedral Omega (and the integer optimization) have `Symbolic{QQ}` entries.
  `alcyon.Symbolic` is bound to the type.
- **Expression utilities**: `src/Symbolic/expressions.jl` → `src/Arithmetic/expressions.jl`;
  `symbols` and `evaluate` of expressions are methods of the generic functions of
  alcyon.Algebra.Polynomials, `substitute` is Arithmetic's (Geometry extends it for cones).
- **Piecewise structures** (`Constraint`, `CaseCondition`, `CaseValue`, `IndexSet`, `Case`, the
  `create*` constructors): `src/Symbolic/piecewise.jl` → `src/LinearAlgebra/piecewise.jl`, next
  to their only user, `SymbolicMatrix`; exported by alcyon.LinearAlgebra.
- **Removed**, without aliases: the module `alcyon.Symbolic` (`src/Symbolic/Symbolic.jl`) and its
  deprecated alias `alcyon.Symbolics`; `alcyon.Value`. Listed in the docs ("Removed names").
- Tests: `test/Symbolic/runtests.jl` → `test/Arithmetic/symbolic.jl` (on `Symbolic{QQ}`),
  `expressions.jl` → `test/Arithmetic/`, `piecewise.jl` → `test/LinearAlgebra/`; the demo script
  → `scripts/LinearAlgebra/piecewise_demo.jl`; the documentation page `docs/src/Symbolic/` merged
  into the Arithmetic and LinearAlgebra pages.

## The module alcyon.Functions (2026)

The user's decision (2026-11-23): the piecewise structures go to a new module `alcyon.Functions`.
`src/LinearAlgebra/piecewise.jl` (until the previous section `src/Symbolic/piecewise.jl`) moved
with `git mv` to `src/Functions/piecewise.jl`, with the new module file `src/Functions/Functions.jl`;
its tests to `test/Functions/` (with a new `runtests.jl`), the demo script to
`scripts/Functions/piecewise_demo.jl`, and a documentation page `docs/src/Functions/index.md`.
alcyon.Functions is loaded after alcyon.Arithmetic (it uses `getIndices`, `getSymbols` and
`Symbolic{D}`) and before alcyon.LinearAlgebra, whose `SymbolicMatrix` holds `Case`s. It exports
`Constraint`, `CaseCondition`, `CaseValue`, `IndexSet`, `Case` (no longer exported by
alcyon.LinearAlgebra).

## The polynomial family Polynomial{C,E,V}; rational functions (2026)

The user's decisions (2026-11-23): polynomials are parametrized as `Polynomial{C,E,V}` (coefficient
domain, exponent domain, `Univariate` / `Multivariate`), with symbolic exponents as a member, an
abstract family with concrete types under it, `C` an alcyon domain tag; rational functions of the
same type.

- `src/Algebra/Polynomials/Polynomials.jl`: the tags `Univariate`, `Multivariate`, the abstract
  type `Polynomial{C,E,V} <: AbstractAlcyonPolynomial`, `coefficient_domain`, `exponent_domain`,
  `variables_kind`.
- `UnivariatePolynomial{B,C} <: Polynomial{C,NN,Univariate}`, `MultivariatePolynomial{B,C} <:
  Polynomial{C,NN,Multivariate}`: the coefficient domain added as a second parameter, computed
  from the ring of the backend (`QQ`, `ZZ`, `AA`, `RR`, `CC`, or the element type); the backend
  type stays first, so `UnivariatePolynomial{Nemo.QQPolyRingElem}` and the tests keep their
  meaning; `UPoly`, `MPoly` are the types over `QQ`.
- New `sparse_polynomials.jl`: `SparsePolynomial{C,E,V}` (terms `coefficient => exponents`),
  for `E = Symbolic{ZZ}` (symbolic exponents) and `E = ZZ` (Laurent polynomials), symbolic
  coefficients; `sparse_polyvar`, `terms`, conversions with the Nemo-backed types. Arithmetic is
  loaded after Polynomials, so the methods for `Symbolic` values (affine normal form of exponents,
  `substitute`, `issymbolic`, symbolic scalars) are added by `src/Arithmetic/symbolic.jl` to
  hooks of the polynomials.
- New `fractions.jl`: `RationalFunction{C,E,V}` (numerator and denominator of the family),
  `num // den`, arithmetic, evaluation, `simplify` (gcd, exponents in `NN`).
- Tests: `test/Algebra/Polynomials/polynomial_family.jl`.

## Symbolic polynomials: affine exponents, factorization, factored forms, decomposition (2026)

The user's decisions (2026-11-24): implement the methods of Watt's papers on symbolic
polynomials (polynomials whose exponents are integer-valued polynomials in parameters) with
their citations; affine exponents, the case of Polyhedral Omega with a symbolic right-hand side,
get their own type; rational functions are factored in a form chosen by a parameter and then
simplified.

- `alcyon.Arithmetic.Symbolic{D}` is abstract, with `AffineSymbolic{D}` (exact affine forms,
  canonical) and `SymbolicExpression{D}`; `Symbolic{D}(x)` builds the affine one when it can.
- `src/Arithmetic/integer_valued.jl`: the polynomial normal form of symbolic values, the
  binomial basis, `is_integer_valued`, `fixed_divisor`.
- `src/Algebra/Polynomials/symbolic_factorization.jl`: gcd, factorization, square-free
  factorization, exact division and `simplify` by Watt's extension algorithms (`:binomial`,
  `:sparse`), coefficient powers through a coprime basis (factor refinement).
- `src/Algebra/Polynomials/factored_fractions.jl`: `factor(r; form)` with the forms
  `:irreducible`, `:cyclotomic`, `:generating_function`; `simplify` of a factored form.
- `src/Algebra/Polynomials/decomposition.jl`: functional decomposition of Laurent polynomials
  (Watt 2009, Kozen-Landau, Zieve) and of symbolic polynomials (Watt 2008).
- The three files are the second loading stage of alcyon.Algebra.Polynomials (they need the
  symbolic values of alcyon.Arithmetic, loaded after the polynomials).
- Citations: `DBLP:conf/dagstuhl/Watt06a`, `DBLP:journals/jal/BachDS93`, `DBLP:conf/mkm/Watt09`,
  `DBLP:journals/jsc/KozenL89`, `arXiv:0710.1902`, `DBLP:conf/iccsa/Watt08`; the papers without
  a DBLP entry are listed in ToDo.md.

## No type aliases (2026)

The user's decision (2026-11-24): the code names its types; an alias such as
`const _SQ = Symbolic{Algebra.QQ}` hides the actual type from the developer and the user. All
type aliases were inlined, in the sources, tests, docstrings, documentation examples and
scripts:

- removed public names: `QQRat` (`alcyon.Algebra`, re-exported by `alcyon.Arithmetic`), now
  `Rational{BigInt}`; `UPoly`, `MPoly` (`alcyon.Algebra.Polynomials`), now
  `UnivariatePolynomial{Nemo.QQPolyRingElem,QQ}`, `MultivariatePolynomial{Nemo.QQMPolyRingElem,QQ}`;
  `AlgebraicStructure` (`alcyon.Algebra`), now the `Union` of the five abstract structure types;
- private aliases: `_SQ`, `_Symbols`, `_Delegating`, `_Scalar`, `_Sym`, `_SymOrNumber`,
  `_AffineForm`, `_PolyForm`, `_Monomial` (and `_PForm`, `_Mono`), `_LTerms`, `_FMRow`,
  `AlgNum`, `PJPoly`, `AnyPoly`, `HVPolyhedron{T}`, `_SparsePolynomial`, `_RationalFunction`,
  and the local `S = SparsePolynomial{C,E,V}` of the symbolic polynomial algorithms;
- in the tests and examples: `SZ`, `SQ`, `AZ`, `V`, `Value`.

Kept: the deprecated names of the alias modules (`SLV.MPoly`, `SLV.QQ`, `PTOPO.QQ`, `Cone`,
`Fan`, ...), which exist only so that old code keeps working, and module shortcuts such as
`const G = alcyon.Geometry` (not types). The removed names are listed in
`docs/src/user-guide/deprecated.md`.

## History rewrite for GitHub (2026-12-04)

GitHub refuses any push whose history holds a file over 100 MB. The history of the RootIsolation
dataset imported from alcyon-lab/RootIsolation held one: a 100.46 MB version of `ds.json` (git blob
`b44a28cc59c675b724fd887e3ae2e1e61e55b24f`, at `ds.json` and `res/ds.json` from commit
`a086cc14` "dataset (5 types) created" until the files were moved; the later, current `ds.json`
files are 9.7 MB and unchanged). With the owner's agreement, only that blob was replaced, by a
short placeholder note, in the 14 commits that held it. Their 176 descendants were rewritten
too (new parents); every other commit kept its exact bytes, hash and signature. Authors,
committers, dates and messages of all commits are unchanged, and every branch and tag tree is
identical (the trees of `merging`, `merged-layout` and `snapshot-placement-start` did not
contain the blob).

Consequences: the commits from `a086cc14` on have new hashes. The recorded upstream tip of
alcyon-lab/RootIsolation in `test/integrity/runtests.jl` is the rewritten one (`ad84e5ac`; the
original is `cd7f4754`), and the hashes quoted in this file, CREDITS.md and the docs were
updated. Hashes quoted in older commit messages refer to the history before the rewrite. The
original history is kept in the local repository of the merge as the branches
`backup/merging-before-strip`, `backup/RootIsolation-before-strip` and the tags
`backup/merged-layout-before-strip`, `backup/snapshot-placement-start-before-strip` (never
pushed).
