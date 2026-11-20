# Run notes of the po-expr prototype (İsmail Tapan, 2023)

Notes by **İsmail Tapan** (branch `po-expr` of https://github.com/zafeirakopoulos/poga, 2023)
on running the Polyhedral Omega prototype of the PO branch (`packages/LinearAlgebra/
PolyhedralOmega.jl`, `types.jl`, and the `packages/LinearAlgebra/{Vertex,Point,Ray,
AbstractPolyhedron,Cone}.jl` of that time). Those files were superseded by POGA
(`polyhedral_omega.jl`, the cones of `alcyon.Geometry`) and are kept in the git history only;
the notes are kept for the record. This was the root file `README-ismail.md` until
consolidation step 5 (2026). Original text:

Polyhedral Omega is under `packages/LinearAlgebra/PolyhedralOmega.jl`
NumberOrExpr defined in `packages/LinearAlgebra/types.jl`

Currently I initialize the project with these steps:
- Open julia repl
- Run `packages/LinearAlgebra/types.jl` line 30 to end
- Run `packages/LinearAlgebra/Vertex.jl` all lines
- Run `packages/LinearAlgebra/Point.jl` all lines 
- Run `packages/LinearAlgebra/Ray.jl` all lines 
- Run `packages/LinearAlgebra/AbstractPolyhedron.jl` all lines 
- Run `packages/LinearAlgebra/Cone.jl` all file 
- Run `packages/LinearAlgebra/PolyhedralOmega.jl` include and using lines
- Run `packages/LinearAlgebra/PolyhedralOmega.jl` function declarations
- in `packages/LinearAlgebra/PolyhedralOmega.jl` after line 287 its all debug and test stuff
