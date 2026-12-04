/-
alcyon.LinearAlgebra: the checkers of its certificates, as programs (no Mathlib).

These are the functions that the executable `alcyon-check` (lean/Main.lean) runs on a JSON
certificate, and that a Lean file can evaluate in the kernel (`decide +kernel`). Their
soundness, that a certificate they accept proves the specification of
Alcyon/Spec/LinearAlgebra.lean, is proved in Alcyon/Checker/LinearAlgebra.lean
(`checkRank_sound`). This file imports no Mathlib, so the executable links only Lean's core.
-/
module

@[expose] public section

namespace Alcyon

/-- A rational matrix as an array of rows; `entry` is `0` outside the array. -/
abbrev Rows := Array (Array Rat)

/-- The entry `(i, j)` of `A` (0-based), `0` outside the array. -/
def Rows.entry (A : Rows) (i j : Nat) : Rat := (A.getD i #[]).getD j 0

/-- Whether `A` has `m` rows of `n` entries each. -/
def Rows.hasShape (A : Rows) (m n : Nat) : Bool := A.size == m && A.all (·.size == n)

/-- `∑_{k < n} f k`. -/
def sumBelow : Nat → (Nat → Rat) → Rat
  | 0, _ => 0
  | n + 1, f => sumBelow n f + f n

/-- Whether `p i` for every `i < n`. -/
def allBelow : Nat → (Nat → Bool) → Bool
  | 0, _ => true
  | n + 1, p => allBelow n p && p n

/-- Whether `A * B = D` for `A : m × k`, `B : k × n`, `D : m × n` (by their entries). -/
def mulEq (m k n : Nat) (A B : Nat → Nat → Rat) (D : Nat → Nat → Rat) : Bool :=
  allBelow m fun i => allBelow n fun j => decide (sumBelow k (fun l => A i l * B l j) = D i j)

namespace LinearAlgebra

/-- A certificate that the rank of the `m × n` rational matrix `M` is `r`: `M = C * R` with
`C : m × r`, `R : r × n`, and the `r × r` minor of `M` on the rows `rows` and the columns
`cols` (0-based) has the right inverse `Inv`. -/
structure RankCert where
  m : Nat
  n : Nat
  r : Nat
  M : Rows
  C : Rows
  R : Rows
  rows : Array Nat
  cols : Array Nat
  Inv : Rows
  deriving Repr

/-- The checker of a rank certificate: `M` has the shape `m × n`, `C * R = M`, the indices of
the minor are in range, and the minor times `Inv` is the identity. -/
def checkRank (c : RankCert) : Bool :=
  c.M.hasShape c.m c.n &&
  mulEq c.m c.r c.n c.C.entry c.R.entry c.M.entry &&
  allBelow c.r (fun a => decide (c.rows.getD a 0 < c.m) && decide (c.cols.getD a 0 < c.n)) &&
  mulEq c.r c.r c.r (fun a b => c.M.entry (c.rows.getD a 0) (c.cols.getD b 0)) c.Inv.entry
    (fun a b => if a = b then 1 else 0)

end LinearAlgebra
end Alcyon
