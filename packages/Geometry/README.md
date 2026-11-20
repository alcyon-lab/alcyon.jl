# alcyon.Geometry

Module file: `Geometry.jl`.

| File / folder | Contents |
|---|---|
| `Point.jl`, `Line.jl`, `Vertex.jl` | points, lines, vertices |
| `AbstractPolyhedron.jl` | the abstract polyhedron type |
| `cones.jl` | polyhedral cones: `Ray`, `PolyhedralCone{T}`, `CombinationOfCones`; `flip`, `flip!`, `isforward`, `primitive`, `vrep_matrix`, `hrepresentation`, `issimplicial`, `ispointed`, `isfulldimensional`, `EliminateLastCoordinate`, `EliminateCoordinates`, `EnumerateFundamentalParallelepiped`, `ComputeRationalFunction`, `ComputeRationalFunctionStr`, `generating_function`, `substitute_cone` |
| `Polyhedron.jl`, `Polytope.jl`, `Fan.jl`, `AbstractPolyhedralComplex.jl` | polyhedra placeholders, loaded by `alcyon.Polyhedra` (src/Polyhedra.jl) |
| `MinkowskiDecomposition/`, `GFPolyhedraArithmetic/`, `PTOPO/` | subpackages (own READMEs and tests) |
| `test/` | tests of the cones (`runtests.jl`, `cones.jl`) |

A `PolyhedralCone{T}` is `{apex + Σ λ_j rays[j] : λ_j ≥ 0, λ_j > 0 if openness[j]}` with a
sign; its rays are kept primitive and sorted (canonical form), so `==` and `hash` compare
cones by content. The entries may be numbers, `alcyon.Symbolic.Value` (a symbolic apex, as in
the MacMahon lifting with an objective) or Symbolics.jl `Num`. The H-representation
`{x : A x ≥ b}` (`e[i] == false`: strict) is optional and computed on demand.
`alcyon.Polyhedra.Cone` is a deprecated alias of `PolyhedralCone`.

## Credits

- **İsmail Tapan**: `Ray`, the canonical cone, combinations of cones, elimination, fundamental
  parallelepipeds, rational generating functions, substitution, from POGA
  (https://github.com/ismltpn/POGA, MIT License) and its `symbolic.jl` branch (POGASymbolic).
  POGA is the finished version of the Polyhedral Omega prototype of Zafeirakis
  Zafeirakopoulos (2023).
- **Zafeirakis Zafeirakopoulos**: `Point`, `Line`, `Vertex`, alcyon's original `Cone` and
  `Ray` (H-representation, cone properties, `flip!`), 2021; docstrings by Sena Erdoğan.
- Subpackages: see their READMEs and `CREDITS.md`.
- Reorganized in consolidation step 1 (2026): `cones.jl` merges the cone code of POGA,
  POGASymbolic and alcyon (see its header and the "from ..." comments).
