# Certification

```@meta
CurrentModule = alcyon.Certification
```

`alcyon.Certification` (`src/Certification/`) gives the results of alcyon's computations a
**proof of correctness in Lean**. alcyon computes; Lean checks. Each certified function also
produces a *witness*: data that makes its result easy to check. A Lean theorem then states
that the result is correct and proves it from the witness. The Lean kernel checks that proof,
so alcyon's algorithms do not have to be trusted. What is trusted:

* the Lean kernel (and its three standard axioms; `verify` rejects `sorry`, and warns about
  `native_decide`, which also trusts Lean's compiler);
* the **specification**: the Lean definition that says what a correct result is
  (`lean/Alcyon/Spec/<M>.lean`, one file per module, with the Julia function it specifies in
  its docstring);
* the translation of the Julia values into Lean terms (`to_lean`: numerals of ℚ, `![…]`,
  `!![…; …]`).

## Layout

| Where | What |
|---|---|
| `src/Certification/Certification.jl` | [`certify`](@ref), [`verify`](@ref), [`Certificate`](@ref), [`lean_file`](@ref), [`to_lean`](@ref), [`certified_functions`](@ref) |
| `src/<M>/certificates.jl` | the certificates of module `<M>`: a method `Certification.certificate(::typeof(f), result, args...)` per certified function `f` (so far `src/LinearAlgebra/certificates.jl`) |
| `lean/` | the Lake project `Alcyon`, with Mathlib (pinned to the tag of the toolchain in `lean/lean-toolchain`) |
| `lean/Alcyon/Spec/<M>.lean` | the specifications |
| `lean/Alcyon/Checker/<M>.lean` | the soundness theorems: a valid witness proves the specification; and the checkers as programs are sound (`checkRank_sound`) |
| `lean/Alcyon/Compute/<M>.lean` | the checkers as programs (`checkRank`), without Mathlib |
| `lean/Main.lean` | the compiled checker `alcyon-check`: reads JSON certificates, runs the checkers of `Alcyon/Compute` |
| `lean/lake.sh` | runs lake with Mathlib's cache and lake's cache inside `lean/.cache` |
| `lean/certificates/` | where `verify` writes the Lean and JSON files (ignored by git) |

Set-up, once: [elan](https://github.com/leanprover/elan), then `lean/lake.sh exe cache get`
(Mathlib's compiled files, about 8 GB in `lean/.lake` and `lean/.cache`) and
`lean/lake.sh build`. Without Lean, certificates are still produced (and their witnesses
checked in Julia); the tests check them with Lean when it is available.

## Usage

```julia
using alcyon
LA = alcyon.LinearAlgebra
r, cert = Certification.certify(LA._rank, LA._exact_matrix([1 2 3; 4 5 6; 7 8 9]))
print(Certification.lean_file(cert))
Certification.verify(cert)        # true: Lean proved RankSpec M 2
```

The Lean file:

```lean
import Alcyon
open Alcyon.LinearAlgebra

/-- alcyon.LinearAlgebra._rank of a 3 × 3 matrix: 2 -/
theorem rank_5c13aa97e51184e0 :
    RankSpec (!![1, 2, 3; 4, 5, 6; 7, 8, 9] : Matrix (Fin 3) (Fin 3) ℚ) 2 :=
  rank_of_certificate _
    (!![1, 2; 4, 5; 7, 8] : Matrix (Fin 3) (Fin 2) ℚ)
    (!![1, 0, -1; 0, 1, 2] : Matrix (Fin 2) (Fin 3) ℚ)
    ![0, 1] ![0, 1]
    (!![-5/3, 2/3; 4/3, -1/3] : Matrix (Fin 2) (Fin 2) ℚ)
    (by decide +kernel) (by decide +kernel)

#print axioms rank_5c13aa97e51184e0
```

`RankSpec M r` is `M.rank = r` (Mathlib's rank). The soundness theorem
`rank_of_certificate` derives it from a factorization `M = C * R` through `r` columns
(rank ≤ r) and an `r × r` minor with a right inverse (rank ≥ r). The kernel checks both
matrix identities by computation. Several certificates are checked in one Lean run with
`verify([c₁, c₂, …])` (loading Mathlib takes about 2 s).

## Certified functions

| Function | Specification | Certificate | Scope |
|---|---|---|---|
| `LinearAlgebra._rank` | `RankSpec M r` | factorization and invertible minor | complete (the rank is proved equal) |

## Two ways to check

| | `verify(c)` (`method = :kernel`) | `verify(c; method = :compiled)` |
|---|---|---|
| What runs | `lean` on a file with the theorem and its proof | the executable `alcyon-check` on the certificate as JSON |
| The checker | the Lean kernel | `checkRank` (`lean/Alcyon/Compute/`), compiled; proved once to be sound: `checkRank_sound : checkRank c = true → RankSpec c.matrix c.r` |
| Trusted | Lean's kernel | Lean's compiler and the JSON reading of `lean/Main.lean`, besides the proved soundness |
| Rank, 30 × 30 | 30 s | 0.1 s |
| Rank, 100 × 100 | (minutes) | 3 s |

The kernel time grows quickly (2.4 s at 5×5, 13 s at 20×20, 30 s at 30×30). Evaluating
`checkRank` itself in the kernel (`decide +kernel`) is not faster (22 s at 30×30): kernel
arithmetic on rationals is the cost. The compiled checker is built on first use by `verify`
(`build_checker()`, a few seconds: it links only Lean's core, not Mathlib). Its input:

```json
{"certificates": [{"name": "rank_…", "kind": "rank", "m": 3, "n": 3, "r": 2,
  "M": [["1","2","3"],["4","5","6"],["7","8","9"]], "C": [["1","2"],["4","5"],["7","8"]],
  "R": [["1","0","-1"],["0","1","2"]], "rows": [0,1], "cols": [0,1],
  "Inv": [["-5/3","2/3"],["4/3","-1/3"]]}]}
```

`lean/lake.sh exe alcyon-check FILE` prints `ok NAME`, `FAIL NAME` or `ERROR NAME: …` for each.

## Adding a certificate

1. State the specification in `lean/Alcyon/Spec/<M>.lean` (a `def … : Prop`; name the Julia
   function in its docstring).
2. Prove a soundness theorem in `lean/Alcyon/Checker/<M>.lean`: hypotheses that a kernel
   computation can check (`decide +kernel`, `norm_num`, `ring`, `linarith`), conclusion the
   specification. `lean/lake.sh build`.
3. In `src/<M>/certificates.jl`, add `Certification.certificate(::typeof(f), result, args...)`.
   It computes the witness *independently* of `f` and returns a `Certificate` whose claim is
   the specification of alcyon's own result. When no witness exists (the result is wrong), it
   throws a `CertificateError`.
4. For the compiled checker: the checker as a program in `lean/Alcyon/Compute/<M>.lean` (no
   Mathlib), its soundness theorem in `lean/Alcyon/Checker/<M>.lean`, its JSON reading in
   `lean/Main.lean` (a new `"kind"`), and the `data` of the `Certificate`.
5. Tests in `test/<M>/certificates.jl`: the witness in Julia, and `verify` (both methods) when
   `Certification.lean_available()`.

## API

```@docs
Main.alcyon.Certification
```

```@autodocs
Modules = [Main.alcyon.Certification]
Filter = t -> !(t isa Module)
```
