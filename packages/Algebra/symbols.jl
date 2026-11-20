# The number "symbols" NN, ZZ, QQ, RR, CC of alcyon. Part of alcyon.Algebra.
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

export NN, RR, CC
public ZZ, QQ

abstract type NN <: AbstractSemigroup end
abstract type ZZ <: AbstractGroup  end
abstract type QQ <: AbstractField end
abstract type RR <: AbstractField end
abstract type CC <: AbstractField end
