# Deprecated aliases

Old module names are kept as alias modules so that existing code keeps working; new code should
use the current names. Each alias re-exports the old API from its new home.

| Deprecated | Use instead |
|---|---|
| `alcyon.Symbolics` | [`alcyon.Symbolic`](symbolic.md) |
| `alcyon.Polyhedra` (with `Cone`, `Fan`) | [`alcyon.Geometry`](geometry.md) (`PolyhedralCone`, `PolyhedralFan`) |
| `alcyon.Geometry.PTOPO` | [`alcyon.Geometry.Curves`](curves.md) (and [`alcyon.Visualization`](visualization.md) for `draw`, `draw_svg`) |
| `alcyon.Geometry.MinkowskiDecomposition` (and `VisualizeDecomposition`) | [`alcyon.Geometry`](geometry.md) (`minkowski_decomposition`, `CalculateSummands`, `chamber_complex`); [`alcyon.Visualization`](visualization.md) (`decomposition_drawing`, `visualize`) |
| `alcyon.Geometry.GFPolyhedraArithmetic` (with `MatrixBOT`) | [`alcyon.Combinatorics`](combinatorics.md), [`alcyon.Algebra.Polynomials`](polynomials.md) (sparse interpolation) |
| `alcyon.LinearAlgebra.POGA` | [`alcyon.Combinatorics`](combinatorics.md) (`PolyhedralOmega`, `polyhedral_omega`), [`alcyon.Geometry`](geometry.md) (cones, `MacmahonLifting`) |
| `alcyon.LinearAlgebra.POGASymbolic` | `alcyon.Combinatorics.PolyhedralOmega(A, b; output = :symbolics)` ([Combinatorics](combinatorics.md)), [`alcyon.Algebra`](algebra.md) (`CallableRationalFunction`) |
| `alcyon.LinearAlgebra.PolyhedralOmega`, `.polyhedral_omega`, `.MacmahonLifting` (bindings) | [`alcyon.Combinatorics`](combinatorics.md) (`PolyhedralOmega`, `polyhedral_omega`), [`alcyon.Geometry`](geometry.md) (`MacmahonLifting`) |
| `alcyon.Algebra.Polynomials.SLV`, `.Milne`, `.RootIsolationBranch` (with `AlgebraicNumber`) | [`alcyon.Algebra.Polynomials`](polynomials.md), [`.RootIsolation`](rootisolation.md), [`alcyon.Arithmetic`](arithmetic.md) |
| `alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility` (h sabri's names; also `RootIsolationBranch.PolynomialUtility`) | the operations of [`alcyon.Algebra.Polynomials`](polynomials.md) (`taylor_shift`, `reversal`, `reflection`, `squarefree_part`, `sign_variations`, `kioustelidis_bound`, `cauchy_bound`, `cauchy_bound_II`, `positive_root_bounds`) and the number helpers of [`alcyon.Arithmetic`](arithmetic.md) |
| `alcyon.Arithmetic.signCount`, `alcyon.Arithmetic.serializeVector` (not exported any more) | `sign_variations` of [`alcyon.Algebra.Polynomials`](polynomials.md); `PolynomialUtility.signCount`, `PolynomialUtility.serializeVector` |
| `alcyon.ComputationGraphs.CompGraphEditor` | [`alcyon.ComputationGraphs`](computationgraphs.md) |
| `alcyon.Algebra.count_lattice_points`, `alcyon.Algebra.latte_string` (bindings) | `count_lattice_points` of [`alcyon.Geometry`](geometry.md), `latte_string` of [`alcyon.Combinatorics`](combinatorics.md) |
| `alcyon.Combinatorics.generating_function(P::Polytope)`, `tangent_cones`, `lattice_points`, `count_lattice_points`, `hypercube_*`, `count_monomials`, `laurent_polynomial`, `native_simplify_count` (re-exports) | [`alcyon.Geometry`](geometry.md) (Brion, lattice points), [`alcyon.Algebra`](algebra.md) (sparse interpolation) |
| `alcyon.Geometry.mgcd` (binding of the curve code of consolidation step 3) | `mgcd` of [`alcyon.Algebra.Polynomials`](polynomials.md) |
| `alcyon.Geometry.PTOPO.QQ` (PTOPO's name of `Rational{BigInt}`; defined only in the alias module since the concept-placement pass) | `QQRat` of [`alcyon.Algebra`](algebra.md) |
| `alcyon.Combinatorics.AbstractComplex`, `alcyon.Combinatorics.PolyhedralComplex` (compatibility names) | `AbstractComplex`, `AbstractPolyhedralComplex` of [`alcyon.Geometry`](geometry.md) |
| `alcyon.Symbolic.createValue` (Gizem Sungu's name; it builds a `CaseValue`) | `createCaseValue` of [`alcyon.Symbolic`](symbolic.md) |
| `alcyon.SmithNormalForm` (the former load-order binding) | `alcyon.LinearAlgebra.SmithNormalForm` ([Linear algebra](linearalgebra.md)); the vendored SmithNormalForm is scheduled for removal; do not build new code on it |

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
