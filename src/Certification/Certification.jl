# alcyon.Certification (src/Certification): every computation with a proof of correctness in
# Lean. Module file. Author: Zafeirakis Zafeirakopoulos, with Claude (2026).
#
# alcyon computes; Lean checks. A certified function `f` has a method
#     Certification.certificate(::typeof(f), result, args...)
# (defined in the module of `f`, e.g. src/LinearAlgebra/certificates.jl) that turns alcyon's own
# result into a `Certificate`: a Lean proposition (the claim, written with a specification of
# lean/Alcyon/Spec/<M>.lean) and a Lean proof of it from data alcyon computes besides the result
# (a witness checked by the Lean kernel through a soundness theorem of
# lean/Alcyon/Checker/<M>.lean). The Lean project is lean/ (Mathlib as a dependency), run
# through lean/lake.sh, which keeps every cache inside the repository.
#
# What is trusted: the Lean kernel, the specification (the claim says what correctness means)
# and the translation of Julia values into Lean terms (`to_lean`). alcyon's algorithms are not.
"""
    alcyon.Certification

Proofs of correctness, in Lean, of the results of alcyon's computations.

`certify(f, args...)` runs `f(args...)` and returns the result with a `Certificate`: a Lean
theorem stating that the result is correct (a specification of `lean/Alcyon/Spec/`) and its
proof, from a witness that alcyon computes besides the result. `verify(cert)` checks it with
Lean (the project `lean/`, with Mathlib); `lean_file(cert)` is the Lean source.

# Examples
```julia
using alcyon
M = [1 2 3; 4 5 6; 7 8 9]
r, cert = Certification.certify(alcyon.LinearAlgebra._rank, M)   # r == 2
print(Certification.lean_file(cert))   # theorem: RankSpec !![1, 2, 3; …] 2, and its proof
Certification.verify(cert)             # true (Lean checked it), or a CertificateError
```

The certified functions are the methods of `Certification.certificate`
(`certified_functions()`).
"""
module Certification

using ..Citation: cite   # the papers implemented here, cited inside the functions

export certify, verify, Certificate, CertificateError, lean_file

"The Lean project of alcyon (specifications, checkers): the folder `lean/` of the repository."
const LEAN_DIR = normpath(joinpath(@__DIR__, "..", "..", "lean"))
"The script that runs lake with every cache inside `lean/`."
const LAKE = joinpath(LEAN_DIR, "lake.sh")
"The compiled checker of the certificates (`lean/Main.lean`, built by `lean/lake.sh build alcyon-check`)."
const CHECKER = joinpath(LEAN_DIR, ".lake", "build", "bin", "alcyon-check")

import JSON

"""
    Certificate(name, claim, proof; imports = ["Alcyon"], opens = String[], source = "", data = nothing)

A Lean theorem `name : claim := proof` about one result of alcyon. `claim` is a Lean
proposition (with a specification of `lean/Alcyon/Spec/`), `proof` a Lean term or tactic
block proving it; `source` describes the computation (the Julia call), as a comment. `data`,
when given, is the same certificate for the compiled checker `alcyon-check` (a JSON object
with its `"kind"`; see `lean/Main.lean`), used by `verify(…; method = :compiled)`.
"""
struct Certificate
    name::String
    claim::String
    proof::String
    imports::Vector{String}
    opens::Vector{String}
    source::String
    data::Union{Nothing,Dict{String,Any}}
end
Certificate(name, claim, proof, imports, opens, source) =
    Certificate(name, claim, proof, imports, opens, source, nothing)
Certificate(name, claim, proof; imports = ["Alcyon"], opens = String[], source = "", data = nothing) =
    Certificate(name, claim, proof, imports, opens, source, data)

"""
    CertificateError(msg, output = "")

A certificate could not be produced (the result is not correct, or no witness was found) or
Lean rejected it (`output` is Lean's message).
"""
struct CertificateError <: Exception
    msg::String
    output::String
end
CertificateError(msg) = CertificateError(msg, "")
Base.showerror(io::IO, e::CertificateError) =
    print(io, "CertificateError: ", e.msg, isempty(e.output) ? "" : "\n" * e.output)

"""
    certificate(f, result, args...)

The `Certificate` that `result` is the correct value of `f(args...)`. A method for each
certified function, defined in the module of `f`; a `CertificateError` when no certificate
exists (the result is wrong).
"""
function certificate end

"""
    certify(f, args...)

`(result, cert)`: the result of `f(args...)`, computed by alcyon, and the `Certificate` of
its correctness (not yet checked: see `verify`). The design is that of certifying algorithms
(McConnell, Mehlhorn, Näher, Schweitzer [DBLP:journals/csr/McConnellMNS11](@cite)): a witness
with the output, checked by a simple checker, here the Lean kernel.
"""
function certify(f, args...)
    cite("DBLP:journals/csr/McConnellMNS11")   # certifying algorithms
    f in certified_functions() ||
        throw(CertificateError("$(f) is not certified (no method of Certification.certificate)"))
    result = f(args...)
    applicable(certificate, f, result, args...) ||
        throw(CertificateError("$(f) is certified, but not for these arguments (see the methods of Certification.certificate)"))
    return result, certificate(f, result, args...)
end

"The certified functions: those with a method of `certificate`."
certified_functions() = unique!(Any[m.sig.parameters[2].instance for m in methods(certificate)
                                    if m.sig isa DataType && length(m.sig.parameters) >= 2 &&
                                       isdefined(m.sig.parameters[2], :instance)])

###############################################################################
#  Julia values as Lean terms
###############################################################################

"""
    to_lean(x)

The Lean term of a Julia value: an integer or rational as a numeral of ℚ (`-5/3`), a vector as
`![…]`, a matrix as `!![…; …]` (Mathlib's notation). The certificates state their claims with
these terms, so they are part of what is trusted.
"""
to_lean(x::Integer) = string(x)
to_lean(x::Rational) = isone(denominator(x)) ? string(numerator(x)) :
                       string(numerator(x), "/", denominator(x))
to_lean(v::AbstractVector) = "![" * join(map(to_lean, v), ", ") * "]"
function to_lean(M::AbstractMatrix)
    m, n = size(M)
    # Mathlib's notation for the empty shapes: !![] (0 × 0), !![;;;] (m × 0), !![,,,] (0 × n)
    m == 0 && return "!![" * repeat(",", n) * "]"
    n == 0 && return "!![" * repeat(";", m) * "]"
    return "!![" * join([join(map(to_lean, M[i, :]), ", ") for i in 1:m], "; ") * "]"
end

"""
    to_lean_fin(v)

The Lean function `Fin k → Fin _` of a vector of (1-based, Julia) indices: `![i₁-1, …]`.
"""
to_lean_fin(v::AbstractVector{<:Integer}) = "![" * join(string.(v .- 1), ", ") * "]"

###############################################################################
#  Lean files and their checking
###############################################################################

function _lean_theorem(c::Certificate)
    io = IOBuffer()
    isempty(c.source) || println(io, "/-- ", c.source, " -/")
    println(io, "theorem ", c.name, " :\n    ", c.claim, " :=\n  ", c.proof)
    return String(take!(io))
end

"""
    lean_file(cert)
    lean_file(certs)

The Lean source of one certificate, or of several in one file (one Lean run checks them all):
the imports, the theorems and, for each, `#print axioms` (which `verify` reads, so that a proof
with `sorry` is never accepted).
"""
lean_file(c::Certificate) = lean_file([c])
function lean_file(cs::AbstractVector{Certificate})
    cs = unique(c -> c.name, cs)   # the same claim twice is one theorem
    io = IOBuffer()
    println(io, "-- Generated by alcyon.Certification (src/Certification/Certification.jl).")
    for imp in unique(reduce(vcat, [c.imports for c in cs]; init = String[]))
        println(io, "import ", imp)
    end
    opens = unique(reduce(vcat, [c.opens for c in cs]; init = String[]))
    isempty(opens) || println(io, "open ", join(opens, " "))
    for c in cs
        println(io)
        print(io, _lean_theorem(c))
    end
    println(io)
    for c in cs
        println(io, "#print axioms ", c.name)
    end
    return String(take!(io))
end

"Whether Lean can be run (the toolchain and the project `lean/` with Mathlib fetched)."
lean_available() = isfile(LAKE) && Sys.which("lake") !== nothing &&
                   isdir(joinpath(LEAN_DIR, ".lake", "packages", "mathlib"))

# the axioms Lean accepts in a certificate: Lean's three axioms, and (with a warning, it trusts
# Lean's compiler) the one of `native_decide`
const _STANDARD_AXIOMS = ("propext", "Classical.choice", "Quot.sound")
const _COMPILER_AXIOMS = ("Lean.ofReduceBool", "Lean.trustCompiler")

"""
    verify(cert; method = :kernel, dir = joinpath(Certification.LEAN_DIR, "certificates"), keep = false)
    verify(certs; …)

Check the certificate(s) with Lean. `true`, or a `CertificateError` with Lean's output.

* `method = :kernel` (default): write the theorems to a file in `dir` (inside `lean/`, ignored
  by git), run `lean` on it in the project `lean/` and read the axioms of each theorem. They
  must be proved from Lean's standard axioms (a proof by `native_decide`, which trusts Lean's
  compiler, is accepted with a warning). Trusted: Lean's kernel.
* `method = :compiled`: write the certificates' `data` as JSON and run the compiled checker
  `alcyon-check` (`lean/Main.lean`, built on first use), whose checkers are proved sound in
  `lean/Alcyon/Checker/` (`checkRank_sound`). Much faster on large inputs (the rank of a 30 × 30
  matrix in 0.1 s, where the kernel needs 30 s; 100 × 100 in about 3 s). Trusted besides the soundness proofs:
  Lean's compiler and the checker's reading of the JSON.

The file is deleted unless `keep`.
"""
verify(c::Certificate; kwargs...) = verify([c]; kwargs...)
function verify(cs::AbstractVector{Certificate}; method::Symbol = :kernel,
                dir = joinpath(LEAN_DIR, "certificates"), keep::Bool = false)
    method in (:kernel, :compiled) || throw(ArgumentError("method must be :kernel or :compiled, not :$method"))
    lean_available() ||
        throw(CertificateError("Lean is not available: install elan, then run `lean/lake.sh exe cache get`"))
    method === :compiled && return _verify_compiled(cs; dir, keep)
    mkpath(dir)
    file = joinpath(dir, "certificate_" * string(hash(map(c -> (c.claim, c.proof), cs)); base = 16) * ".lean")
    write(file, lean_file(cs))
    out = IOBuffer()
    proc = run(pipeline(ignorestatus(`$LAKE env lean $file`); stdout = out, stderr = out))
    output = String(take!(out))
    keep || rm(file; force = true)
    proc.exitcode == 0 || throw(CertificateError("Lean rejected the certificate", output))
    for c in cs
        m = match(Regex("'" * c.name * "' (?:depends on axioms: \\[([^\\]]*)\\]|does not depend on any axioms)"), output)
        m === nothing && throw(CertificateError("no axioms reported for $(c.name)", output))
        axioms = m.captures[1] === nothing ? String[] : strip.(split(m.captures[1], ","))
        bad = filter(a -> !(a in _STANDARD_AXIOMS) && !(a in _COMPILER_AXIOMS), axioms)
        isempty(bad) || throw(CertificateError("$(c.name) uses the axioms $(join(bad, ", "))", output))
        any(a -> a in _COMPILER_AXIOMS, axioms) &&
            @warn "$(c.name) is proved by native_decide (it trusts Lean's compiler)"
    end
    return true
end

"""
    build_checker()

Build the compiled checker `alcyon-check` (`lean/lake.sh build alcyon-check`; a few seconds, it
links only Lean's core). Returns its path.
"""
function build_checker()
    out = IOBuffer()
    proc = run(pipeline(ignorestatus(`$LAKE build alcyon-check`); stdout = out, stderr = out))
    proc.exitcode == 0 && isfile(CHECKER) ||
        throw(CertificateError("could not build alcyon-check", String(take!(out))))
    return CHECKER
end

# the JSON input of alcyon-check: {"certificates": [{"name": …, "kind": …, …}, …]}
_checker_json(cs) = JSON.json(Dict("certificates" => [merge(Dict{String,Any}("name" => c.name), c.data) for c in cs]))

function _verify_compiled(cs::AbstractVector{Certificate}; dir, keep)
    cs = unique(c -> c.name, cs)
    nodata = [c.name for c in cs if c.data === nothing]
    isempty(nodata) ||
        throw(CertificateError("no data for the compiled checker: $(join(nodata, ", ")) (use method = :kernel)"))
    isfile(CHECKER) || build_checker()
    mkpath(dir)
    file = joinpath(dir, "certificate_" * string(hash(map(c -> c.data, cs)); base = 16) * ".json")
    write(file, _checker_json(cs))
    out = IOBuffer()
    proc = run(pipeline(ignorestatus(`$CHECKER $file`); stdout = out, stderr = out))
    output = String(take!(out))
    keep || rm(file; force = true)
    oks = Set(m.captures[1] for m in eachmatch(r"^ok (\S+)$"m, output))
    failed = [c.name for c in cs if !(c.name in oks)]
    proc.exitcode == 0 && isempty(failed) ||
        throw(CertificateError("the compiled checker rejected $(join(failed, ", "))", output))
    return true
end

end # module
