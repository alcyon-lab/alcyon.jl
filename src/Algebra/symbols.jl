# The number "symbols" NN, ZZ, QQ, RR, CC, AA (2026) of alcyon, and the tag Symbolic{D} of
# domains with parameters (2026). Part of alcyon.Algebra.
# Author: Zafeirakis Zafeirakopoulos (alcyon core, 2021: src/Algebra/Symbols.jl, moved here with
# git mv). Consolidation step 2 (2026): they stay abstract types (used as type tags, e.g.
# LinearSystem{ZZ,NN}), and are thin wrappers of the Nemo rings, see backends.jl:
# `ZZ(3)` is `Nemo.ZZ(3)`, `backend(QQ) === Nemo.QQ`, and alcyon's ZZ/QQ are accepted wherever
# a coefficient ring is expected (polynomial rings, Ring/Field).
#
# Nemo and AbstractAlgebra export their own `ZZ` and `QQ` (ring objects). So that code using
# both alcyon.Algebra and Nemo has no ambiguous names, alcyon's `ZZ` and `QQ` are public but not
# exported (NN, RR, CC do not clash and are exported): write `Algebra.ZZ`, or
# `using alcyon.Algebra: ZZ, QQ` when Nemo is not used in the same scope.
#
# QQRat (= Rational{BigInt}, the Julia type of the exact rationals, i.e. of the values of QQ)
# was defined in src/Algebra/Polynomials/rings.jl (consolidation step 2) and is defined
# here, beside QQ, since the reorganization by concept (it is a number type, not a polynomial
# concept). It does not clash with Nemo and is exported.

export NN, RR, CC, QQRat
public ZZ, QQ, AA, Symbolic

"""
    NN

The natural numbers, as a type tag (the additive semigroup `ℕ`): e.g. `LinearSystem{ZZ,NN}`
is a system with integer coefficients whose solutions are in `ℕ`.
"""
abstract type NN <: AbstractSemigroup end
"""
    ZZ

The integers: a type tag (e.g. `LinearSystem{ZZ,NN}`) and a thin wrapper of `Nemo.ZZ`
(`ZZ(3)`, `zero(ZZ)`, `backend(ZZ) === Nemo.ZZ`, `Ring(ZZ)`). Public, not exported (Nemo
exports its own `ZZ`): write `Algebra.ZZ` or `using alcyon.Algebra: ZZ`.
"""
abstract type ZZ <: AbstractGroup  end
"""
    QQ

The rational numbers: a type tag and a thin wrapper of `Nemo.QQ` (`QQ(1//2)`, `one(QQ)`,
`backend(QQ) === Nemo.QQ`, `Field(QQ)`). Public, not exported, like [`ZZ`](@ref).
"""
abstract type QQ <: AbstractField end
"""
    QQRat

`Rational{BigInt}`, the Julia type of the exact rational numbers: the concrete values of
[`QQ`](@ref) (whose backend is `Nemo.QQ`; `backend(QQRat) === Nemo.QQ`). The coefficients of
alcyon's polynomials over QQ, the endpoints of isolating intervals and the rationals of
alcyon.Arithmetic are `QQRat`s.
"""
const QQRat = Rational{BigInt}
"""
    AA

The algebraic numbers (the algebraic closure of `QQ`), as a type tag and a thin wrapper of
Nemo's `QQBarField()` (`backend(AA)`, `AA(2)`, `sqrt(AA(2))`, `Field(AA)`). Public, not
exported: `AA` is a common alias of AbstractAlgebra (`const AA = AbstractAlgebra`). (2026,
Zafeirakis Zafeirakopoulos)
"""
abstract type AA <: AbstractField end
"""
    Symbolic{D}

Elements of the domain `D` with symbols (parameters), as a type tag: `Symbolic{ZZ}`,
`Symbolic{QQ}`, `Symbolic{RR}`, `Symbolic{AA}`, ... The entries are numbers of `D`, symbols or
expressions in parameters (`Symbol`, `Expr` or `alcyon.Symbolic.Value`, e.g.
`[:t, :(2s - 1)]`).

`LinearSystem{Symbolic{ZZ},NN}` is a system `A x ≥ b` with an integer matrix `A` and a
symbolic right-hand side `b`, solved for non-negative integer `x` by Polyhedral Omega for
given values of the parameters: `solve(S, values)` (alcyon.Combinatorics) and, with an
objective function, `solve(S, f, values)` (alcyon.Optimization). The other domains have no
algorithms yet.

Public, not exported: `alcyon.Symbolic` is the module of symbolic values, so write
`alcyon.Algebra.Symbolic{ZZ}` or `using alcyon.Algebra: Symbolic`. (2026, Zafeirakis
Zafeirakopoulos)
"""
abstract type Symbolic{D} end
"""
    RR

The real numbers, as a type tag (a field symbol; the backend is `Nemo.RealField()`).
"""
abstract type RR <: AbstractField end
"""
    CC

The complex numbers, as a type tag (a field symbol; the backend is `Nemo.ComplexField()`).
"""
abstract type CC <: AbstractField end
