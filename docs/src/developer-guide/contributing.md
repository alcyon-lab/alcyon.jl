# Contributor Guidelines

## Layout

Every subpackage of alcyon is a submodule in `packages/`, on the standard layout checked by
`test/layout.jl`:

- `packages/<Concept>/<Concept>.jl` is the module file; the module path follows the folder
  (`packages/Algebra/Polynomials/RootIsolation` is `alcyon.Algebra.Polynomials.RootIsolation`);
- one lowercase `<topic>.jl` file per sub-concept, included by the module file;
- nested `<Subconcept>/` folders on the same pattern;
- `test/runtests.jl`, run by the root suite (`test/runtests.jl` lists it);
- `scripts/`, `benchmarks/`, `data_generators/` for code the module never loads (it runs in
  alcyon's environment, `test/jl.sh --project=. <script>`: a package a script needs is a
  dependency of alcyon);
- no `Project.toml` or other `*.toml`, `.gitignore`, `.gitkeep`, `.vscode/`, `docs/build/` or
  `LICENSE*` files below `packages/`, `ext/`, `src/`: alcyon is one package with one
  `Project.toml` and one `LICENSE`, at the root;
- no `src/` folders and no `README.md` under `packages/`: the documentation of a subpackage is
  its page in `doc/src/` (this site), its module docstring and the docstrings of its functions;
- data goes to `data/<source>/`, never next to the code.

`src/alcyon.jl` includes the subpackages in dependency order; `ext/` holds the package
extensions for heavy optional dependencies (GLMakie, Genie).

## Code

- Every file starts with a header comment that says what the file holds, which module it is
  part of, and who wrote it (authors and origin, with the upstream repository when the code
  was merged from elsewhere). Author credit lines belong in file headers and in
  `CREDITS.md`, not in docstrings.
- Every exported name has a docstring; the documentation is built with `checkdocs = :exports`.
  Do not put a comment between a docstring and the definition it documents (that detaches the
  docstring).
- Cite the papers a function implements inside the function with `cite("DBLP:…")`
  (`using ..Citation: cite`; see [Citation](../citation.md)); the key must be a real DBLP key.
  Refer to the same paper in the docstring with `[DBLP:…](@cite)` if it helps the reader. The
  documentation lists every citation by function and builds the bibliography from them.
- Do not fix bugs of merged code silently: a fix is a commit of its own, named in the tests
  (`@test_broken` becomes `@test` with a comment naming the fix).
- Do not add methods to Base functions on Base types (type piracy).

## Tests and documentation

Run from the repository root, with `test/jl.sh` (a memory-capped Julia with the depot inside
the repository):

```sh
test/jl.sh --project=. -e 'using Pkg; Pkg.test()'      # the root suite
test/jl.sh test/integrity/runtests.jl                   # merge integrity
test/jl.sh --project=doc doc/make.jl                    # the documentation (0 errors expected)
test/check_all.sh                                       # everything, stopping at the first failure
```

The documentation is built from `doc/` by `doc/make.jl` (Documenter and DocumenterCitations;
`makeDocs.jl` at the root runs it). Pages are in `doc/src/`; `credits.md`, `merge.md` and
`citations.md` are generated at build time (from `CREDITS.md`, `merge.md` and the `cite` calls),
so edit the sources, not the generated files.

## Credit

Credit is kept everywhere: when you add or merge code, add yourself to the header of the file
and to `CREDITS.md`, and keep upstream history when
you merge a repository (`git subtree add`, or a merge with `--allow-unrelated-histories`).
