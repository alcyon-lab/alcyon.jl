# Deprecated aliases

Old module names are kept as alias modules so that existing code keeps working; new code should
use the current names. Each alias re-exports the old API from its new home.

| Deprecated | Use instead |
|---|---|
| `alcyon.Symbolics` | [`alcyon.Symbolic`](../Symbolic/index.md) |
| `alcyon.Polyhedra` (with `Cone`, `Fan`) | [`alcyon.Geometry`](../Geometry/index.md) (`PolyhedralCone`, `PolyhedralFan`) |
| `alcyon.Geometry.PTOPO` | [`alcyon.Geometry.Curves`](../Geometry/Curves/index.md) (and [`alcyon.Visualization`](../Visualization/index.md) for `draw`, `draw_svg`) |
| `alcyon.Geometry.MinkowskiDecomposition` (and `VisualizeDecomposition`) | [`alcyon.Geometry`](../Geometry/index.md) (`minkowski_decomposition`, `CalculateSummands`, `chamber_complex`); [`alcyon.Visualization`](../Visualization/index.md) (`decomposition_drawing`, `visualize`) |
| `alcyon.Geometry.GFPolyhedraArithmetic` (with `MatrixBOT`) | [`alcyon.Combinatorics`](../Combinatorics/index.md), [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md) (sparse interpolation) |
| `alcyon.LinearAlgebra.POGA` | [`alcyon.Combinatorics`](../Combinatorics/index.md) (`PolyhedralOmega`, `polyhedral_omega`), [`alcyon.Geometry`](../Geometry/index.md) (cones, `MacmahonLifting`) |
| `alcyon.LinearAlgebra.POGASymbolic` | `alcyon.Combinatorics.PolyhedralOmega(A, b; output = :symbolics)` ([Combinatorics](../Combinatorics/index.md)), [`alcyon.Algebra`](../Algebra/index.md) (`CallableRationalFunction`) |
| `alcyon.LinearAlgebra.PolyhedralOmega`, `.polyhedral_omega`, `.MacmahonLifting` (bindings) | [`alcyon.Combinatorics`](../Combinatorics/index.md) (`PolyhedralOmega`, `polyhedral_omega`), [`alcyon.Geometry`](../Geometry/index.md) (`MacmahonLifting`) |
| `alcyon.Algebra.Polynomials.SLV`, `.Milne`, `.RootIsolationBranch` (with `AlgebraicNumber`) | [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md), [`.RootIsolation`](../Algebra/Polynomials/RootIsolation/index.md), [`alcyon.Arithmetic`](../Arithmetic/index.md) |
| `alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility` (h sabri's names; also `RootIsolationBranch.PolynomialUtility`) | the operations of [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md) (`taylor_shift`, `reversal`, `reflection`, `squarefree_part`, `sign_variations`, `kioustelidis_bound`, `cauchy_bound`, `cauchy_bound_II`, `positive_root_bounds`) and the number helpers of [`alcyon.Arithmetic`](../Arithmetic/index.md) |
| `alcyon.Arithmetic.signCount`, `alcyon.Arithmetic.serializeVector` (not exported any more) | `sign_variations` of [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md); `PolynomialUtility.signCount`, `PolynomialUtility.serializeVector` |
| `alcyon.ComputationGraphs.CompGraphEditor` | [`alcyon.ComputationGraphs`](../ComputationGraphs/index.md) |
| `alcyon.Algebra.count_lattice_points`, `alcyon.Algebra.latte_string` (bindings) | `count_lattice_points` of [`alcyon.Geometry`](../Geometry/index.md), `latte_string` of [`alcyon.Combinatorics`](../Combinatorics/index.md) |
| `alcyon.Combinatorics.generating_function(P::Polytope)`, `tangent_cones`, `lattice_points`, `count_lattice_points`, `hypercube_*`, `count_monomials`, `laurent_polynomial`, `native_simplify_count` (re-exports) | [`alcyon.Geometry`](../Geometry/index.md) (Brion, lattice points), [`alcyon.Algebra`](../Algebra/index.md) (sparse interpolation) |
| `alcyon.Geometry.mgcd` (binding of the curve code of consolidation step 3) | `mgcd` of [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md) |
| `alcyon.Geometry.PTOPO.QQ` (PTOPO's name of `Rational{BigInt}`; defined only in the alias module since the concept-placement pass) | `QQRat` of [`alcyon.Algebra`](../Algebra/index.md) |
| `alcyon.Combinatorics.AbstractComplex`, `alcyon.Combinatorics.PolyhedralComplex` (compatibility names) | `AbstractComplex`, `AbstractPolyhedralComplex` of [`alcyon.Geometry`](../Geometry/index.md) |
| `alcyon.Symbolic.createValue` (Gizem Sungu's name; it builds a `CaseValue`) | `createCaseValue` of [`alcyon.Symbolic`](../Symbolic/index.md) |
| `alcyon.SmithNormalForm` (the former load-order binding) | `alcyon.LinearAlgebra.SmithNormalForm` ([Linear algebra](../LinearAlgebra/index.md)); the vendored SmithNormalForm is scheduled for removal; do not build new code on it |

## The alias modules

```@docs
Main.alcyon.Symbolics
Main.alcyon.Polyhedra
Main.alcyon.Geometry.PTOPO
Main.alcyon.Geometry.MinkowskiDecomposition
Main.alcyon.Combinatorics.GFPolyhedraArithmetic
Main.alcyon.Combinatorics.GFPolyhedraArithmetic.MatrixBOT
Main.alcyon.Combinatorics.POGA
Main.alcyon.Combinatorics.POGASymbolic
Main.alcyon.Algebra.Polynomials.SLV
Main.alcyon.Algebra.Polynomials.Milne
Main.alcyon.Algebra.Polynomials.RootIsolationBranch
Main.alcyon.Algebra.Polynomials.RootIsolationBranch.PolynomialUtility
Main.alcyon.Algebra.Polynomials.RootIsolationBranch.AlgebraicNumber
Main.alcyon.ComputationGraphs.CompGraphEditor
```

Names defined by the aliases themselves (the old type names):

```@autodocs
Modules = [Main.alcyon.Polyhedra, Main.alcyon.Geometry.PTOPO, Main.alcyon.Geometry.MinkowskiDecomposition,
           Main.alcyon.Combinatorics.GFPolyhedraArithmetic, Main.alcyon.Combinatorics.GFPolyhedraArithmetic.MatrixBOT,
           Main.alcyon.Combinatorics.POGA, Main.alcyon.Combinatorics.POGASymbolic, Main.alcyon.Algebra.Polynomials.SLV, Main.alcyon.Algebra.Polynomials.Milne,
           Main.alcyon.Algebra.Polynomials.RootIsolationBranch,
           Main.alcyon.Algebra.Polynomials.RootIsolationBranch.PolynomialUtility,
           Main.alcyon.Algebra.Polynomials.RootIsolationBranch.AlgebraicNumber,
           Main.alcyon.ComputationGraphs.CompGraphEditor]
Filter = t -> !(t isa Module)
```
