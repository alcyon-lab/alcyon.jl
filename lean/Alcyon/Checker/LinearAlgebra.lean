/-
alcyon.LinearAlgebra: certificates of its computations, and their soundness.

The rank certificate of an `m × n` rational matrix `M` of rank `r`:
* a factorization `M = C * R` with `C` of size `m × r` (so `rank M ≤ r`), and
* rows `rows` and columns `cols` of `M` whose `r × r` submatrix has a right inverse `Inv`
  (so that minor is invertible, and `rank M ≥ r`).
Both conditions are equalities of explicit rational matrices, checked by the kernel
(`decide +kernel`), so the certificate is checked without trusting alcyon's elimination.

`checkRank_sound`: the program `checkRank` (Alcyon/Compute/LinearAlgebra.lean), which the
executable `alcyon-check` runs on JSON certificates, accepts only certificates whose claim
holds.
-/
module

public import Alcyon.Spec.LinearAlgebra
public import Alcyon.Compute.LinearAlgebra

@[expose] public section

namespace Alcyon.LinearAlgebra

/-- The rank certificate is sound: a factorization through `r` columns and an invertible
`r × r` minor determine the rank. -/
theorem rank_of_certificate {m n r : ℕ} (M : Matrix (Fin m) (Fin n) ℚ)
    (C : Matrix (Fin m) (Fin r) ℚ) (R : Matrix (Fin r) (Fin n) ℚ)
    (rows : Fin r → Fin m) (cols : Fin r → Fin n) (Inv : Matrix (Fin r) (Fin r) ℚ)
    (hCR : C * R = M) (hInv : M.submatrix rows cols * Inv = 1) : RankSpec M r := by
  apply le_antisymm
  · -- rank M = rank (C * R) ≤ rank C ≤ r
    rw [← hCR]
    exact (Matrix.rank_mul_le_left C R).trans C.rank_le_width
  · -- the minor is a unit, so its rank is r, and a submatrix has at most the rank of M
    have hunit : IsUnit (M.submatrix rows cols) :=
      (Matrix.isUnit_iff_isUnit_det _).mpr (Matrix.isUnit_det_of_right_inverse hInv)
    have h := Matrix.rank_of_isUnit _ hunit
    rw [Fintype.card_fin] at h
    exact h ▸ Matrix.rank_submatrix_le M rows cols

/-- The rank 0: the zero matrix (no minor needed). -/
theorem rank_zero_of_certificate {m n : ℕ} (M : Matrix (Fin m) (Fin n) ℚ) (h : M = 0) :
    RankSpec M 0 := by
  subst h; exact Matrix.rank_zero

end Alcyon.LinearAlgebra

/-! ### The checkers as programs (Alcyon/Compute) are sound -/

namespace Alcyon

theorem sumBelow_eq (n : ℕ) (f : ℕ → ℚ) : sumBelow n f = ∑ k : Fin n, f k := by
  induction n with
  | zero => simp [sumBelow]
  | succ n ih => rw [sumBelow, ih, Fin.sum_univ_castSucc]; simp

theorem allBelow_iff (n : ℕ) (p : ℕ → Bool) : allBelow n p = true ↔ ∀ i < n, p i = true := by
  induction n with
  | zero => simp [allBelow]
  | succ n ih =>
    simp only [allBelow, Bool.and_eq_true, ih]
    constructor
    · rintro ⟨h1, h2⟩ i hi
      rcases Nat.lt_succ_iff_lt_or_eq.mp hi with h | rfl
      · exact h1 i h
      · exact h2
    · intro h
      exact ⟨fun i hi => h i (by omega), h n (by omega)⟩

/-- `mulEq` accepts only a true matrix product. -/
theorem mulEq_sound {m k n : ℕ} {A B D : ℕ → ℕ → ℚ} (h : mulEq m k n A B D = true) :
    (Matrix.of fun (i : Fin m) (l : Fin k) => A i l) * (Matrix.of fun (l : Fin k) (j : Fin n) => B l j)
      = Matrix.of fun (i : Fin m) (j : Fin n) => D i j := by
  ext i j
  simp only [mulEq, allBelow_iff, decide_eq_true_eq] at h
  have := h i i.2 j j.2
  rw [sumBelow_eq] at this
  simpa [Matrix.mul_apply] using this

namespace LinearAlgebra

/-- The matrix of a rank certificate: its `m × n` array `M` as a matrix of Mathlib. -/
def RankCert.matrix (c : RankCert) : Matrix (Fin c.m) (Fin c.n) ℚ :=
  Matrix.of fun i j => c.M.entry i j

/-- The checker `checkRank` is sound: when it accepts a certificate, the rank of its matrix is
its `r`. -/
theorem checkRank_sound (c : RankCert) (h : checkRank c = true) : RankSpec c.matrix c.r := by
  simp only [checkRank, Bool.and_eq_true] at h
  obtain ⟨⟨⟨_, hCR⟩, hidx⟩, hInv⟩ := h
  rw [allBelow_iff] at hidx
  simp only [Bool.and_eq_true, decide_eq_true_eq] at hidx
  let rows : Fin c.r → Fin c.m := fun a => ⟨c.rows.getD a 0, (hidx a a.2).1⟩
  let cols : Fin c.r → Fin c.n := fun a => ⟨c.cols.getD a 0, (hidx a a.2).2⟩
  refine rank_of_certificate c.matrix (Matrix.of fun i k => c.C.entry i k)
    (Matrix.of fun k j => c.R.entry k j) rows cols (Matrix.of fun a b => c.Inv.entry a b)
    (mulEq_sound hCR) ?_
  have h1 := mulEq_sound hInv
  have hone : (Matrix.of fun (a b : Fin c.r) => if (a : ℕ) = b then (1 : ℚ) else 0) = 1 := by
    ext a b
    simp [Matrix.one_apply, Fin.val_inj]
  rw [hone] at h1
  exact h1

end LinearAlgebra
end Alcyon
