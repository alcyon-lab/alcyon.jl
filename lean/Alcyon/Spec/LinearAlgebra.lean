/-
alcyon.LinearAlgebra: what its computations mean (the specifications).

Each definition states, for given inputs and output of an alcyon function, the claim that the
output is correct. A certificate (Alcyon/Checker/LinearAlgebra.lean) proves the claim for one
computation. The Julia function a specification belongs to is named in its docstring; the
Julia side (src/LinearAlgebra/certificates.jl) writes the claim with the same definition.
-/
module

public import Mathlib.LinearAlgebra.Matrix.Rank

@[expose] public section

namespace Alcyon.LinearAlgebra

/-- The specification of `alcyon.LinearAlgebra._rank(M)` (rank over ℚ by Gaussian elimination,
src/LinearAlgebra/exact_linear_algebra.jl): `r` is the rank of the rational matrix `M`. -/
def RankSpec {m n : ℕ} (M : Matrix (Fin m) (Fin n) ℚ) (r : ℕ) : Prop :=
  M.rank = r

/-- `x` is a solution of the linear system `LinearSystem{C,S}(A, b, e)` of alcyon
(src/LinearAlgebra/linear_system.jl): row `i` is the equation `A i ⬝ᵥ x = b i` when `e i`, and the
inequality `A i ⬝ᵥ x ≥ b i` otherwise. The solution domain `S` is the type `α`. -/
def IsSolution {α : Type*} [Semiring α] [PartialOrder α] {m n : ℕ}
    (A : Matrix (Fin m) (Fin n) α) (b : Fin m → α) (e : Fin m → Bool) (x : Fin n → α) : Prop :=
  ∀ i, if e i then A i ⬝ᵥ x = b i else b i ≤ A i ⬝ᵥ x

end Alcyon.LinearAlgebra
