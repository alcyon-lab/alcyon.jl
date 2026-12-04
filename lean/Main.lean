/-
alcyon-check: the compiled checker of alcyon's certificates (lake exe alcyon-check FILE...).

Each FILE (or standard input, with no FILE) is a JSON object {"certificates": [...]}; each
certificate has a "name", a "kind" and the data of its kind:
  "rank": "m", "n", "r" (naturals), "M" (m × n), "C" (m × r), "R" (r × n), "Inv" (r × r)
          (matrices: arrays of rows of rationals written as strings "p" or "p/q"), "rows",
          "cols" (0-based indices of the minor). Claim: the rank of M over ℚ is r.
For each certificate it prints `ok NAME` (the checker accepted it), `FAIL NAME` (it did not)
or `ERROR NAME: …` (it could not be read), and exits with 0 when every certificate is ok.

The checkers are the programs of Alcyon/Compute/ (here: `checkRank`); their soundness is
proved in Alcyon/Checker/ (`checkRank_sound`: an accepted certificate proves `RankSpec`). What
is trusted besides Lean's kernel: Lean's compiler, and this file's reading of the JSON.
-/
import Lean.Data.Json
import Alcyon.Compute.LinearAlgebra

open Alcyon Alcyon.LinearAlgebra

def parseRat (s : String) : Except String Rat :=
  match s.splitOn "/" with
  | [a] => match a.toInt? with
    | some z => pure z
    | none => throw s!"not a rational: {s}"
  | [a, b] => match a.toInt?, b.toNat? with
    | some z, some d => if d = 0 then throw s!"zero denominator: {s}" else pure (mkRat z d)
    | _, _ => throw s!"not a rational: {s}"
  | _ => throw s!"not a rational: {s}"

def field (j : Lean.Json) (k : String) : Except String Lean.Json := j.getObjVal? k

def getNat (j : Lean.Json) (k : String) : Except String Nat := do (← field j k).getNat?

def getNats (j : Lean.Json) (k : String) : Except String (Array Nat) := do
  (← (← field j k).getArr?).mapM (·.getNat?)

def getRows (j : Lean.Json) (k : String) : Except String Rows := do
  (← (← field j k).getArr?).mapM fun row => do (← row.getArr?).mapM fun x => do parseRat (← x.getStr?)

/-- The verdict of the checker of the certificate's kind. -/
def check (j : Lean.Json) : Except String Bool := do
  match ← (← field j "kind").getStr? with
  | "rank" =>
    let c : RankCert := { m := ← getNat j "m", n := ← getNat j "n", r := ← getNat j "r",
                          M := ← getRows j "M", C := ← getRows j "C", R := ← getRows j "R",
                          rows := ← getNats j "rows", cols := ← getNats j "cols",
                          Inv := ← getRows j "Inv" }
    pure (checkRank c)
  | k => throw s!"unknown kind {k}"

def checkFile (input : String) : IO Bool := do
  let j ← IO.ofExcept (Lean.Json.parse input)
  let certs ← IO.ofExcept (do (← field j "certificates").getArr?)
  let mut allOk := true
  for c in certs do
    let name := (c.getObjValAs? String "name").toOption.getD "?"
    match check c with
    | .ok true => IO.println s!"ok {name}"
    | .ok false => IO.println s!"FAIL {name}"; allOk := false
    | .error e => IO.println s!"ERROR {name}: {e}"; allOk := false
  return allOk

def main (args : List String) : IO UInt32 := do
  let inputs : List String ← if args.isEmpty then pure [← (← IO.getStdin).readToEnd]
               else args.mapM fun (a : String) => IO.FS.readFile (System.FilePath.mk a)
  let mut allOk := true
  for input in inputs do
    allOk := (← checkFile input) && allOk
  return if allOk then 0 else 1
