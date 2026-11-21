# Contributor Guidelines

## Layout

alcyon is one Julia package. Its module tree is replicated in top-level folders, and the
sources, tests, documentation, benchmarks and scripts of a module are in the respective folder
(the layout restructure of 2026; until then every module was a folder `packages/<Concept>/`
holding all of them). `test/layout.jl` checks this standard:

- `src/alcyon.jl` is the root module; it includes the submodules in dependency order.
- `src/<M>/<M>.jl` is the module file of `alcyon.<M>`; beside it, one lowercase (snake_case)
  `<topic>.jl` file per topic, included by the module file. Nested modules follow the same
  pattern: `src/Algebra/Polynomials/RootIsolation/RootIsolation.jl` is
  `alcyon.Algebra.Polynomials.RootIsolation`. The module path follows the folder, and only
  module folders and module files are CamelCase; a lowercase folder inside a module folder
  holds data of the module (for example `src/ComputationGraphs/assets/`).
- Every `module X` in `src/` is a folder module (`src/.../X/X.jl`), a deprecated alias module
  (in a `compat.jl` file, or in a module file with a docstring that starts "Deprecated alias
  module"), or one of the small internal modules that live in a topic file:
  `RootIsolation.SturmModule` (`sturm.jl`) and `RootIsolation.VincentModule` (`vincent.jl`),
  h sabri's module structure, and `Polynomials.PRS` (`subresultants.jl`). Such a module is
  documented on its parent's page and tested in its parent's test folder; a new one is added to
  the allowlist `INLINE_MODULES` of `test/layout.jl`.
- `test/<M>/runtests.jl` holds the tests of `alcyon.<M>` (with topic test files beside it, and
  `test/<M>/<Sub>/runtests.jl` for a nested module); `test/runtests.jl` runs them all, and
  every test file must be reached from it (through `include` or a runner's list of files). See
  [Testing](testing.md).
- `docs/src/<M>/index.md` is the documentation page of `alcyon.<M>`
  (`docs/src/Geometry/Curves/index.md` for `alcyon.Geometry.Curves`); `docs/src/user-guide/`
  and `docs/src/developer-guide/` hold the guides. See
  [Documentation and citations](documentation.md).
- `benchmarks/<M>/` and `scripts/<M>/` hold code that the module never loads: benchmarks,
  demos, tools. It runs in alcyon's environment, `test/jl.sh --project=. <file>`, so a package
  a script needs is a dependency of alcyon.
- `test/`, `docs/src/`, `benchmarks/` and `scripts/` mirror `src/`: a CamelCase folder there is
  a module folder of `src/` (the same relative path); lowercase folders are auxiliary folders
  inside a module folder (for example `test/Algebra/Polynomials/RootIsolation/upstream/`, h
  sabri's own test scripts), besides `test/integrity/` and the two guides.
- Data goes to `data/<source>/`, never next to the code; a program that generates a dataset
  lives next to it (`data/rootisolation/generators/`,
  `data/alcyon-lab-RootIsolation/generators/`).
- `ext/` holds the package extensions for heavy optional dependencies (GLMakie, Genie), as
  `*Ext.jl` files only.
- No `Project.toml` or other `*.toml`, `.gitignore`, `.gitkeep`, `.vscode/`, `docs/build/` or
  `LICENSE*` files below `src/` and `ext/`: alcyon is one package with one `Project.toml` and
  one `LICENSE`, at the root. No `README.md` under `src/`: a module is documented by its page,
  its module docstring and the docstrings of its functions.

To add a module `alcyon.<M>`: create `src/<M>/<M>.jl` (`module <M> ... end`) and include it from
`src/alcyon.jl` (or from the module file of its parent), add `test/<M>/runtests.jl` and list it
in `test/runtests.jl`, add `docs/src/<M>/index.md` and list it in the pages of `docs/make.jl`.

## Code

- Every file starts with a header comment that says what the file holds, which module it is
  part of, and who wrote it (authors and origin, with the upstream repository when the code
  was merged from elsewhere). Author credit lines belong in file headers and in
  `CREDITS.md`, not in docstrings.
- Every exported name has a docstring; the documentation is built with `checkdocs = :exports`.
  A function that cites a paper gets a docstring too, even when it is not exported, so that its
  references appear in the API (see [Documentation and citations](documentation.md)). Do not
  put a comment between a docstring and the definition it documents (that detaches the
  docstring).
- Cite the papers a function implements inside the function with `cite("DBLP:…")` or
  `cite("arXiv:…")` (`using ..Citation: cite`; see [Citation](../Citation/index.md)); the key
  must be a real DBLP or arXiv key. Refer to the same paper in the docstring with
  `[DBLP:…](@cite)` if it helps the reader. The documentation lists every citation by function
  and builds the bibliography from them.
- Do not fix bugs of merged code silently: a fix is a commit of its own, named in the tests
  (`@test_broken` becomes `@test` with a comment naming the fix). Known bugs and planned
  changes are listed in the [ToDo](todo.md).
- Do not add methods to Base functions on Base types (type piracy).

## Checks

Run from the repository root:

```sh
test/check_all.sh          # merge integrity, the root test suite, the documentation build
```

See [Testing](testing.md) for the single checks.

## Credit

Credit is kept everywhere: when you add or merge code, add yourself to the header of the file
and to `CREDITS.md` ([Credits](credits.md)), and keep upstream history when you merge a
repository (`git subtree add`, or a merge with `--allow-unrelated-histories`); move files with
`git mv`, in commits of their own, so that git can link each file to its history.

To find the original authors of a file, use `git blame -C -C -C <file>` (it follows lines
across moves, copies and merges). `git log --follow` follows renames only on the first-parent
path of the file and stops at the merge that brought the code in (`git subtree add` or a merge
under a path prefix), so for merged code it shows only the commits after the merge. The
earlier history is reached with `git log` on the pre-merge path through the merge's second
parent, for example `git log a87a3874^2 -- julia/src/Sturm/Sturm.jl` (h sabri's RootIsolation;
the merges and the upstream paths are listed in `merge.md`). `.mailmap` maps the git
identities of each contributor to one name, so `git shortlog -sne` counts each person once.
