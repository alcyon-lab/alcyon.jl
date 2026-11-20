# archive/ — historical code of GFPolyhedraArithmetic (not loaded)

These files are kept for reference and credit. They are **not loaded** by alcyon, not part of
its API and not tested. They are by **Betsani** (git name; the email suggests Eugenia Betsani)
and **Zafeirakis Zafeirakopoulos**,
https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic (2026), and were
`packages/Geometry/GFPolyhedraArithmetic/{deprecated,Purgatory,Code/G4.jl,Code/becnhmarks}`
until consolidation step 4.

| Folder / file | Contents |
|---|---|
| `deprecated/` | example black boxes (`Blackboxes.jl`: hypercube, simplex, hypercube_brion, simplicial cones, cone_sum), LattE examples and comparison with `latte-count` (`LatteExamples.jl`, `LatteCompare.jl`), a dense interpolation baseline (`DenseBaseline.jl`); `Project.toml` is the environment of these scripts (kept beside them) |
| `Purgatory/` | earlier Ben-Or–Tiwari / Berlekamp–Massey experiments (see its README) |
| `Code/G4.jl` | the determinant of a 24×24 polynomial matrix by `find_det` (now `alcyon.Algebra.Polynomials`) |
| `Code/becnhmarks/` | `methods/BoT.jl`, `methods/BoTNemo.jl` (signed `.rat` parser, modular evaluation, minimal polynomials modulo primes, Chinese remaindering) and `Test.jl` |

What became library code: `Blackboxes.jl`'s `hypercube_brion`, `cone_sum` and the hypercube's
closed form are in `../generating_functions.jl`; `LatteExamples.jl`'s `read_latte_hrep` and
the signed parser of `BoT.jl` are in `../latte.jl`; `Code/Functions.jl` and `Code/MatrixBOT.jl`
are `packages/Algebra/Polynomials/sparse_interpolation.jl` and `sparse_determinants.jl`. Data
paths point to `data/GFPolyhedraArithmetic/` (updated in consolidation step 4; `Code/G4.jl`
loads alcyon instead of including `MatrixBOT.jl`).
