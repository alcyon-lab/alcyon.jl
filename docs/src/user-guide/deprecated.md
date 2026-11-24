# Deprecated aliases

Old module names are kept as alias modules so that existing code keeps working; new code should
use the current names. Each alias re-exports the old API from its new home.

| Deprecated | Use instead |
|---|---|
| `alcyon.Polyhedra` (with `Cone`, `Fan`) | [`alcyon.Geometry`](../Geometry/index.md) (`PolyhedralCone`, `PolyhedralFan`) |
| `alcyon.Geometry.PTOPO` | [`alcyon.Geometry.Curves`](../Geometry/Curves/index.md) (and [`alcyon.Visualization`](../Visualization/index.md) for `draw`, `draw_svg`) |
| `alcyon.Geometry.MinkowskiDecomposition` (and `VisualizeDecomposition`) | [`alcyon.Geometry`](../Geometry/index.md) (`minkowski_decomposition`, `CalculateSummands`, `chamber_complex`); [`alcyon.Visualization`](../Visualization/index.md) (`decomposition_drawing`, `visualize`) |
| `alcyon.Geometry.GFPolyhedraArithmetic` (with `MatrixBOT`) | [`alcyon.Combinatorics`](../Combinatorics/index.md), [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md) (sparse interpolation) |
| `alcyon.LinearAlgebra.MacmahonLifting` (binding) | `MacmahonLifting` of [`alcyon.Geometry`](../Geometry/index.md) |
| `alcyon.Algebra.Polynomials.SLV`, `.Milne`, `.RootIsolationBranch` (with `AlgebraicNumber`) | [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md), [`.RootIsolation`](../Algebra/Polynomials/RootIsolation/index.md), [`alcyon.Arithmetic`](../Arithmetic/index.md) |
| `alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility` (h sabri's names; also `RootIsolationBranch.PolynomialUtility`) | the operations of [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md) (`taylor_shift`, `reversal`, `reflection`, `squarefree_part`, `sign_variations`, `kioustelidis_bound`, `cauchy_bound`, `cauchy_bound_II`, `positive_root_bounds`) and the number helpers of [`alcyon.Arithmetic`](../Arithmetic/index.md) |
| `alcyon.Arithmetic.signCount`, `alcyon.Arithmetic.serializeVector` (not exported any more) | `sign_variations` of [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md); `PolynomialUtility.signCount`, `PolynomialUtility.serializeVector` |
| `alcyon.ComputationGraphs.CompGraphEditor` | [`alcyon.ComputationGraphs`](../ComputationGraphs/index.md) |
| `alcyon.Algebra.count_lattice_points`, `alcyon.Algebra.latte_string` (bindings) | `count_lattice_points` of [`alcyon.Geometry`](../Geometry/index.md), `latte_string` of [`alcyon.Combinatorics`](../Combinatorics/index.md) |
| `alcyon.Combinatorics.generating_function(P::Polytope)`, `tangent_cones`, `lattice_points`, `count_lattice_points`, `hypercube_*`, `count_monomials`, `laurent_polynomial`, `native_simplify_count` (re-exports) | [`alcyon.Geometry`](../Geometry/index.md) (Brion, lattice points), [`alcyon.Algebra`](../Algebra/index.md) (sparse interpolation) |
| `alcyon.Geometry.mgcd` (binding of the curve code of consolidation step 3) | `mgcd` of [`alcyon.Algebra.Polynomials`](../Algebra/Polynomials/index.md) |
| `alcyon.Geometry.PTOPO.QQ` (PTOPO's name of `Rational{BigInt}`; defined only in the alias module since the concept-placement pass) | `Rational{BigInt}` |
| `alcyon.Combinatorics.AbstractComplex`, `alcyon.Combinatorics.PolyhedralComplex` (compatibility names) | `AbstractComplex`, `AbstractPolyhedralComplex` of [`alcyon.Geometry`](../Geometry/index.md) |
| `alcyon.Functions.createValue` (Gizem Sungu's name; it builds a `CaseValue`; `alcyon.Symbolic.createValue` until 2026) | `createCaseValue` of [`alcyon.Functions`](../Functions/index.md) |
| `alcyon.SmithNormalForm` (the former load-order binding) | `alcyon.LinearAlgebra.SmithNormalForm` ([Linear algebra](../LinearAlgebra/index.md)); the vendored SmithNormalForm is scheduled for removal; do not build new code on it |

## The alias modules

```@docs
Main.alcyon.Polyhedra
Main.alcyon.Geometry.PTOPO
Main.alcyon.Geometry.MinkowskiDecomposition
Main.alcyon.Combinatorics.GFPolyhedraArithmetic
Main.alcyon.Combinatorics.GFPolyhedraArithmetic.MatrixBOT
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
           Main.alcyon.Algebra.Polynomials.SLV, Main.alcyon.Algebra.Polynomials.Milne,
           Main.alcyon.Algebra.Polynomials.RootIsolationBranch,
           Main.alcyon.Algebra.Polynomials.RootIsolationBranch.PolynomialUtility,
           Main.alcyon.Algebra.Polynomials.RootIsolationBranch.AlgebraicNumber,
           Main.alcyon.ComputationGraphs.CompGraphEditor]
Filter = t -> !(t isa Module)
```

## Removed names

These names were removed without a deprecated alias (the owner's decision, 2026): Polyhedral
Omega is the method `solve(S::LinearSystem{ZZ,NN}; output)` of
[`alcyon.LinearAlgebra`](../LinearAlgebra/index.md#Polyhedral-Omega), and its variant with an
objective function, `solve(S, f, values; output)`, is integer optimization, in
[`alcyon.Optimization`](../Optimization/index.md). A system `A x ≥ b` is
`LinearSystem{ZZ,NN}(A, b)` (`alcyon.LinearAlgebra`, with `ZZ`, `NN` of `alcyon.Algebra`).

| Removed | Use instead |
|---|---|
| `alcyon.Combinatorics.polyhedral_omega(A, b)` (also `alcyon.LinearAlgebra.polyhedral_omega`) | `solve(LinearSystem{ZZ,NN}(A, b))` (the default `output = :generating_function`) |
| `alcyon.Combinatorics.PolyhedralOmega(A, b; output)` -> `(cones, fpps, r)` (also `alcyon.LinearAlgebra.PolyhedralOmega`) | `solve(LinearSystem{ZZ,NN}(A, b); output)` returns `r` (`:fraction`, `:string`, `:generating_function`, `:symbolics`); `output = :cones` returns `(cones, fpps)` |
| `polyhedral_omega(A, b, f, values)`, `PolyhedralOmega(A, b, f, values; output)` | `alcyon.Optimization.solve(LinearSystem{ZZ,NN}(A, b), f, values; output)` (the vector of generating functions; `output = :cones` returns `(cones, fpps)`) |
| `alcyon.Combinatorics.solve` (Polyhedral Omega, in alcyon.Combinatorics from the concept-placement pass to 2026) | [`alcyon.LinearAlgebra`](../LinearAlgebra/index.md#Polyhedral-Omega)`.solve` (also exported by `alcyon`): it solves a linear Diophantine system |
| the module `alcyon.Symbolic` and its alias `alcyon.Symbolics` (dissolved in 2026; `alcyon.Symbolic` is now the type below) | its contents moved by concept: the symbolic scalar `Value` and the expression utilities to [`alcyon.Arithmetic`](../Arithmetic/index.md), the piecewise structures (`Constraint`, `CaseCondition`, `CaseValue`, `IndexSet`, `Case`, `create*`) to the new module [`alcyon.Functions`](../Functions/index.md) |
| `alcyon.Symbolic.Value` (`alcyon.Value`) | `alcyon.Arithmetic.Symbolic{D}` (also `alcyon.Symbolic{D}`), a value of the domain `D` with symbols, e.g. `Symbolic{QQ}(:t)`; it merged with the domain tag `alcyon.Algebra.Symbolic{D}` of 2026 |
| `alcyon.Algebra.Symbolic{D}` (the domain tag, briefly in 2026) | `alcyon.Arithmetic.Symbolic{D}`, e.g. `LinearSystem{Symbolic{ZZ},NN}` |
| the keywords `rf_as_string = true`, `as_generating_function = true` | `output = :string`, `output = :generating_function` |
| `solve(S::LinearSystem{ZZ,NN})` -> `(cones, fpps, r)` (a changed return value, not a removed name) | `solve(S)` now returns the generating function; `solve(S; output = :cones)` the cones and parallelepipeds, `solve(S; output = :fraction)` the former `r` (in `x1, …, xn`) |
| the alias modules `alcyon.LinearAlgebra.POGA` and `alcyon.LinearAlgebra.POGASymbolic` (with `Cone`) | the names above; the cones (`PolyhedralCone` for `Cone`, `MacmahonLifting`, `EliminateCoordinates`, …) are [`alcyon.Geometry`](../Geometry/index.md)'s, `Value` (now `Symbolic{D}`) is [`alcyon.Arithmetic`](../Arithmetic/index.md)'s, `CallableRationalFunction` [`alcyon.Algebra`](../Algebra/index.md)'s; `POGASymbolic.PolyhedralOmega(A, b)` is `solve(LinearSystem{ZZ,NN}(A, b); output = :symbolics)` |
| `alcyon.Geometry.ComputeRationalFunction(cone, fpp)`, `ComputeRationalFunction(cone, fpp, X)`, `ComputeRationalFunctionStr(cone, fpp)` | `to_fraction`, `to_expression(·, X)`, `expression_string` (of [`alcyon.Algebra`](../Algebra/index.md)) of `generating_function(cone, fpp)` |
| `alcyon.Algebra.poga_string` | `alcyon.Algebra.expression_string` |
| the type aliases `alcyon.Algebra.QQRat` (also `alcyon.Arithmetic.QQRat`), `alcyon.Algebra.Polynomials.UPoly`, `MPoly`, `alcyon.Algebra.AlgebraicStructure` (removed in 2026: the code names its types; `alcyon.Algebra.Polynomials.SLV.MPoly` stays, a name of the deprecated SLV module) | `Rational{BigInt}`; `UnivariatePolynomial{Nemo.QQPolyRingElem,QQ}`, `MultivariatePolynomial{Nemo.QQMPolyRingElem,QQ}` (with `QQ` of `alcyon.Algebra`); `Union{AbstractSemigroup,AbstractMonoid,AbstractGroup,AbstractRing,AbstractField}` |
