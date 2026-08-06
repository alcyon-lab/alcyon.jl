# LattE example polytopes (H-representation)

These files are taken unmodified from the `latte-int-doc` Debian package
(`/usr/share/doc/latte-int/examples/`), which ships the example suite of
[LattE integrale](https://github.com/latte-int/latte) (GPL-2, Copyright
2002-2004 J. De Loera, D. Haws, R. Hemmecke, P. Huggins, J. Tauzer,
R. Yoshida).

All of them are **H-representations** (facet inequalities), either in
LattE's native format (no file extension, or `.latte`: first line
`nrows ncols`, each row `b a_1 ... a_n` meaning `b + a.x >= 0`, with
optional `linearity` / `nonnegative` lines) or in cddlib's `.ine` format
(same row convention, wrapped in `H-representation ... begin/end`; read
with `latte-count --cdd`).

| file            | source                          | dim | LattE count |
|-----------------|----------------------------------|-----|-------------|
| `example1`      | LattE examples/example1          | 2   | 3           |
| `example2`      | LattE examples/example2          | 2   | 2           |
| `cube_3.ine`    | LattE examples/cubes/cube_3.ine  | 3   | 27          |
| `cube_4.ine`    | LattE examples/cubes/cube_4.ine  | 4   | 81          |
| `24_cell`       | LattE examples/24_cell           | 4   | 33          |
| `hickerson-10`  | LattE examples/hickerson/hickerson-10 | 5 | 24        |
| `garcia`        | LattE examples/garcia            | 6   | 1           |
| `birkhoff-4.latte` | LattE examples/birkhoff/birkhoff-4.latte | 16 | 24  |
| `magic4x4`      | LattE examples/magic4x4          | 16  | 8           |

Chosen to span a range of dimensions (2 to 16) and lattice-point counts (1
to 81) while staying small enough that a brute-force scan of an explicit
bounding box (used to build the ground-truth blackbox in
[`LatteExamples.jl`](LatteExamples.jl)) is still fast; larger LattE stress
examples (e.g. `magic5x5`, `birkhoff-6`, `cuww1`) were excluded for that
reason, not because our method can't be pointed at them.
