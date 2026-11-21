# Testing

## Running Julia: `test/jl.sh`

`test/jl.sh` runs Julia for this repository with a hard memory cap, so that a heavy install or
precompilation cannot exhaust the machine: the process runs in a `systemd-run --user` scope
with `MemoryMax` (6 GB by default, `JL_MEM`) and no swap; if the cap is hit, only that Julia
process is killed. At most two such processes run at a time (`JL_SLOTS`); further calls wait
for a free slot. The package depot is `.julia-depot/` inside the repository (gitignored), so
the packages alcyon needs are installed there, not in your own depot. Arguments are passed to
`julia`:

```sh
test/jl.sh --project=. -e 'using alcyon'                 # load alcyon
test/jl.sh --project=. scripts/Arithmetic/continued_fraction_demo.jl   # run a script
```

It is a development tool: users of alcyon run plain `julia` (see
[Getting started](../user-guide/getting-started.md)).

## All checks: `test/check_all.sh`

`test/check_all.sh` runs every check of the repository, in order, and stops at the first
failure:

1. the merge integrity, `test/jl.sh test/integrity/runtests.jl` (git only, no alcyon);
2. the root test suite, `test/jl.sh --project=. -e 'using Pkg; Pkg.test()'`;
3. the documentation build, `test/jl.sh --project=docs docs/make.jl` (0 errors and 0 warnings
   expected; see [Documentation and citations](documentation.md)).

## The root test suite

`test/runtests.jl` is the test entry point of the package (`Pkg.test()`), in the test
environment `test/Project.toml`. It runs

- `test/toplevel.jl`, the tests of the root module `src/alcyon.jl` (loading, submodules,
  deprecated aliases), and a check that every path written in backticks in `CREDITS.md`,
  `README.md`, `ToDo.md` and `docs/src/**/*.md` exists at HEAD (paths of earlier stages or of
  upstream repositories, named as history, are listed in its `HISTORICAL_PATHS`);
- `test/layout.jl`, the layout standard (below);
- the tests of every module, `test/<M>/runtests.jl`, mirroring `src/<M>/` (for example
  `test/Algebra/Polynomials/RootIsolation/runtests.jl` for
  `alcyon.Algebra.Polynomials.RootIsolation`). Each is included in a fresh module
  (`include_isolated`), so that the top-level definitions of the test files (helpers,
  constants) do not collide between modules; a module's `runtests.jl` includes its topic test
  files (`test/Geometry/cones.jl`, ...) and, where they exist, those of its nested modules
  (`test/Geometry/runtests.jl` runs `test/Geometry/Curves/runtests.jl`).

A new module's tests are added to the list in `test/runtests.jl`; `test/layout.jl` fails if a
test file (`test/**/*.jl`) is not reached from the runner: a new topic test file must be added
to its module's `runtests.jl`.

Bugs of the original code that are not fixed yet are recorded as `@test_broken` (or
`@test_skip` for tests that need the network or software that is not installed, such as Oscar),
with a comment, so that the suite shows the real state of the code and a fix turns into an
"Unexpected Pass". They are listed in the [ToDo](todo.md).

## The layout test: `test/layout.jl`

It checks the layout standard described in [Contributing](contributing.md), on the files git
sees (tracked, and untracked but not ignored):

- every module folder `src/<M>` has its module file `src/<M>/<M>.jl` defining `module <M>`, and
  its tests `test/<M>/runtests.jl`; `src/` holds `alcyon.jl` and module folders only, and no
  test, script, benchmark or documentation folders;
- every `.jl` file of `src/` other than `src/alcyon.jl` and the module files `<M>/<M>.jl` has a
  lowercase (snake_case) name;
- every `module X` in `src/` is a folder module, a deprecated alias module (in a `compat.jl`,
  or with a docstring "Deprecated alias module ...") or one of the inline modules listed in
  `INLINE_MODULES` (`SturmModule`, `VincentModule`, `PRS`);
- `test/`, `docs/src/`, `benchmarks/` and `scripts/` mirror `src/`: a CamelCase folder there is
  a module folder of `src/`, a lowercase folder is inside a module folder (or one of
  `test/integrity/`, `docs/src/user-guide/`, `docs/src/developer-guide/`); every module
  folder of `docs/src/` has its page `index.md`;
- there is no `packages/` or `doc/` folder any more;
- no `*.toml`, `.gitignore`, `.gitkeep`, `.vscode/`, `docs/build/` or `LICENSE*` below `src/`
  and `ext/`, one `LICENSE` in the repository (at the root), no README under `src/`, only
  `*Ext.jl` files in `ext/`;
- the root of `test/` holds only the runner, `layout.jl`, `toplevel.jl`, `integrity/`, the
  scripts, `Project.toml` and the module folders (no concept tests at the root);
- every `test/**/runtests.jl` is reachable from `test/runtests.jl`, and so is every other
  `test/**/*.jl` (through `include`, or named by a runner that runs it as a script, like h
  sabri's `upstream/` scripts), except `test/integrity/` and the files listed in
  `NOT_RUN_TESTS` (upstream's own runner `upstream/runAllTests.jl`).

## The merge integrity test: `test/integrity/`

`test/integrity/runtests.jl` checks, with git only, that the merge of the upstream
repositories into alcyon (2026, see [How this repository was merged](merge.md)) lost nothing:

- every imported upstream tip is an ancestor of `HEAD` (history and authorship kept);
- the tag `merged-layout` (the state right after all merges) is an ancestor of `HEAD`, and
  every file contributed upstream is present there and unchanged, or its change is listed with
  a reason (`EXCEPTIONS`). The comparison is made at the tag, not at `HEAD`, so later
  reorganizations (such as the layout restructure that moved `packages/` to `src/`, `test/`,
  ...) do not affect it;
- every data file listed in `test/integrity/data_manifest.tsv` exists under `data/` with the
  blob hash of its upstream file (files added to `data/` later, such as the dataset
  generators, are not listed and not checked);
- no tracked file contains conflict markers.
