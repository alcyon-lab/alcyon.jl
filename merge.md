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

Each package's README lists what differs from the Maple code. Tests: SLV 107, Milne 26,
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
test/jl.sh --project=test/ml_optimal_method test/ml_optimal_method/runtests.jl
test/jl.sh --project=test/minkdecomp        test/minkdecomp/runtests.jl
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

## Reorganization by mathematical concept (in progress)

After `merged-layout`, the code is regrouped by mathematical concept rather than by the
repository it came from, following a concept map of the whole code base. Decisions:

- **Cones**: one `PolyhedralCone` type in Geometry, with everything about cones
  (definition, canonical form, flips, elimination, fundamental parallelepiped,
  generating function, signed combinations, evaluation). Polyhedral Omega and the other
  algorithms use it.
- **Symbolic values**: a new subpackage `packages/Symbolic`, which the cones use for
  parametric entries.
- **Polynomials**: Alcyon's own polynomial types, used by all Alcyon code, with Nemo and
  AbstractAlgebra as the backend.
- **Algebraic numbers and the like**: a new module `packages/Arithmetic` (algebraic
  numbers, continued fractions, intervals, …).
- **Polytopes and polyhedra**: Alcyon's own types, with Polyhedra.jl and CDDLib as the
  backend.
- **Algebraic structures** (`Algebra/Structures.jl`, `Symbols.jl`): left as they are, used
  as wrappers for Nemo's structures, and possibly given their own implementations later
  with Nemo as the fallback.

Each consolidated file names the original authors of the code it contains; see also
CREDITS.md. Bugs fixed along the way are switched from `@test_broken` to `@test` and
noted in the commit messages.
