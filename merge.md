# How this repository was merged

This document explains how the `merging` branch was put together from several
repositories, which decisions were made along the way, and how to check the result.
Who wrote what is recorded in [CREDITS.md](CREDITS.md).

`main` is untouched (still the initial commit). Nothing was pushed anywhere.

## Ground rules

- **Credit is kept.** Wherever upstream had git history, it was merged as history, so
  `git log` and `git blame` show the original authors. Every import is also described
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
3. **Reorganization by mathematical concept** (in progress, see the last section): code
   is regrouped by concept (cones, polynomials, algebraic numbers, …) instead of by origin.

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
| `packages/SmithNormalForm/` | `alcyon.LinearAlgebra.SmithNormalForm` | vendored SmithNormalForm.jl (third party, MIT) |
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
side rather than being forced into one tree.

### 6. github.com/hsabri75/rootisolation → `modules/RootIsolation/` + `data/rootisolation/`

The repository is 228 MB, mostly data. On a temporary clone, `git filter-branch
--index-filter` removed everything except `*.jl`, `Project.toml`, `README.md` and
`LICENSE*` from every commit (15 commits remain, all by h sabri). That history was then
merged with `git subtree add`. The data (`.pol`, `.dat`, `.json`, `.txt`; 29,100 files,
201 MB) was copied without history to `data/rootisolation/`, keeping paths. Plots, images,
PDFs and the shell/Python/notebook files were not merged. The scripts use paths relative
to the current directory, so run them from `data/rootisolation/`.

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
used `git mv`, so `git log --follow` reaches the original commits. Integration edits are
marked with `alcyon integration` comments. Also in this stage:

- **Citation** became `packages/Citation` (`alcyon.Citation`).
- **MathData** (`packages/MathData`, new) is the interface from Alcyon to math-data:
  readers for its data formats and a client for its server API.
- **POGA and the PO prototype** were merged into one subpackage. The prototype script
  (`packages/LinearAlgebra/PolyhedralOmega.jl`, `types.jl`) was removed from the tree,
  and its 30 test cases became tests. POGA's Symbolics.jl variant stays side by side.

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
# XLVII-47's alternative Minkowski/chamber code (needs its own environment; parts need Oscar)
test/jl.sh --project=packages/Geometry/alternatives/test packages/Geometry/alternatives/test/runtests.jl
test/jl.sh --project=doc doc/make.jl                   # the documentation (Documenter + citations)
test/check_all.sh                                      # all of the above, stopping at the first failure
```

**Merge integrity** (`test/integrity/runtests.jl`, using only git and Test) checks that:

1. every imported upstream tip (17 of them) is an ancestor of HEAD, so history and
   authorship are kept;
2. every file each upstream branch or repository contributed is present at tag
   `merged-layout` with byte-identical content, following the documented moves. Every
   intentional difference is listed in a table with its reason, and stale entries fail
   the test;
3. all 30,529 data files in `data/` match the git blobs recorded from upstream
   (`test/integrity/data_manifest.tsv`);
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
test keeps checking file contents against the `merged-layout` tag; git history (`git log
--follow`, `git blame -C -C`) links each new file to its origin, because every move was
done as a pure `git mv` commit before the content changed.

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
| Citation fixes (`badc784e`) | regex boundary, every `cite` on a line, per-cite replacement | 2032 / 128 |
| 1 (`7926673e`–`13f2f70d`) | `alcyon.Symbolic` (POGA's `Value` without type piracy; Piecewise and Gizem Sungu's structures merged); `Geometry/cones.jl` with `PolyhedralCone` and `Ray` (POGA's cone + Alcyon's properties and H-representation; elimination, fundamental parallelepiped, generating function, signed combinations, substitution); Polyhedral Omega as a function of `alcyon.LinearAlgebra` (which also solves the `POGA` module-name problem); POGASymbolic on the shared cones | 2252 / 110 |
| 2 (`cc923fce`–`a6b0a968`) | `alcyon.Algebra` as Nemo wrappers (Operation/Semigroup/Monoid/Group now constructible); own `UnivariatePolynomial` / `MultivariatePolynomial` types (dense/sparse, Nemo or AbstractAlgebra backend, per-ring variables instead of SLV's global registry); `alcyon.Arithmetic` (RootOf, continued fractions, intervals, number helpers); the two byte-identical RootIsolation copies collapsed; Descartes, Sturm, Vincent, bivariate and Milne as algorithm files on the same polynomial type; `alcyon.LinearAlgebra` out of `src/` (no more shadowing of Base `Matrix`/`Vector`; `LinearSystem` constructible and solved by Polyhedral Omega) | 2304 / 32 |
| 3 (`18443a20`–`0f7769dc`) | own `Polyhedron`/`Polytope` on a Polyhedra.jl backend (H/V conversion, faces, containment, Minkowski sum); `PolyhedralFan` and a real `normal_fan`; Minkowski decomposition and chamber complex as algorithm files (the `tol` bug that broke every `CalculateSummands` call fixed); XLVII-47's Oscar versions kept in `Geometry/alternatives/`, never loaded; curves split out of PTOPO; `alcyon.Polyhedra` as a compatibility module | 2449 / 15 |
| 4 (`08cc9f30`–`03fb1d44`) | `mgcd`, `content(p, v)`, `normalize` moved to Polynomials; `alcyon.Geometry.Curves` (`ParametricCurves.jl` = PTOPO, `ImplicitCurves.jl` placeholder); one `RationalGeneratingFunction` type (Laurent exponents, exact evaluation with limits at single-term poles, conversions to POGA's fraction, POGASymbolic's expression and LattE strings) used by cones, Polyhedral Omega and the LattE parser; sparse interpolation (Berlekamp–Massey, Ben-Or–Tiwari, Hankel determinants) in Polynomials; `alcyon.Combinatorics` with Brion-style generating functions and lattice-point counting; GFPolyhedraArithmetic's historical code in `Combinatorics/archive/` | 2783 / 13 |
| 5 (`3818fb8e`–`a343b427`) | `alcyon.Visualization` (backend-agnostic drawing data + SVG for curves, points, rays, cones, polytopes, fans and Minkowski decompositions; GLMakie as an extension); `alcyon.AI` out of `src/` (Autoencoder and jin Hussein's method-selection network ported to the current Flux API); `alcyon.Optimization` out of `src/`; Citation, MathData, ComputationGraphs (web assets in `assets/`) and SmithNormalForm (now under LinearAlgebra) on the standard layout; root-level leftovers removed or filed under `scripts/`; `test/layout.jl` enforces the layout | 3132 / 13 |
| 6, docs (`e1d20641`–`6c33ea8e`) | documentation build fixed (`doc/make.jl`, `doc/Project.toml`, root `makeDocs.jl` as entry point); one Documenter page per concept, written from the subpackage READMEs, which were then removed (`test/layout.jl` forbids README files under `packages/`); docstrings for every exported name (`checkdocs = :exports`); citations: `cite("DBLP:…")` calls in the implementing functions (27 calls, 11 papers, each verified against its DBLP record), a scanner in `alcyon.Citation` that attributes citations to functions, a bibliography and a "citations by function" page through DocumenterCitations; `test/check_all.sh` | 3165 / 13 |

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

### Result

`src/` contains only `alcyon.jl`. `packages/` contains one folder per concept, each on the
standard layout: AI, Algebra (with Polynomials and Polynomials/RootIsolation), Arithmetic,
Citation, Combinatorics, ComputationGraphs, Geometry (with Curves, and `alternatives/` for
code that needs Oscar), LinearAlgebra (with POGASymbolic and SmithNormalForm), MathData,
Optimization, Symbolic, Visualization. `ext/` holds the GLMakie and Genie extensions.

Old module paths keep working through deprecated alias modules (`alcyon.Polyhedra`,
`alcyon.Symbolics`, `Geometry.PTOPO`, `Geometry.MinkowskiDecomposition`,
`Geometry.GFPolyhedraArithmetic`, `LinearAlgebra.POGA`, `Polynomials.SLV`,
`Polynomials.Milne`, `Polynomials.RootIsolationBranch`); the root README lists them.

From `merged-layout` to the end of step 5 the suite went from 2029 passing / 131 broken
to 3165 passing / 13 broken (after the docs step), with 0 failures throughout: 118 recorded bugs in the original
code were fixed during consolidation (each one named in the commit messages and in the
tests' "fixed in consolidation step N" comments), and the rest of the growth is new tests
for the consolidated APIs. The remaining 13 broken tests are documented limitations
(e.g. `isforward` of the zero ray, `primitive` of non-integral rational rays, parts of
the alternative implementations that need Oscar).

