# alcyon.Algebra (src/Algebra): algebraic structures and polynomials.
#   structures.jl   Operation, Semigroup, Monoid, Group, Ring, Field
#   symbols.jl      the number symbols NN, ZZ, QQ, RR, CC; QQRat = Rational{BigInt}
#   backends.jl     delegation of the structures to Nemo / AbstractAlgebra (`backend`)
#   Polynomials/    alcyon.Algebra.Polynomials (with sparse interpolation, consolidation step 4)
#   rational_functions.jl  RationalGeneratingFunction (consolidation step 4),
#                   CallableRationalFunction (İsmail Tapan; concept-placement pass)
#   rational_function_simplification.jl  count_monomials, laurent_polynomial,
#                   native_simplify_count, load_rat_blackbox: simplification and counting by
#                   black-box sparse interpolation (GFPolyhedraArithmetic; from
#                   alcyon.Combinatorics in the concept-placement pass)
# Authors: Zafeirakis Zafeirakopoulos (alcyon core, 2021: src/Algebra.jl, moved here with git mv),
# Sena Erdoğan (docstrings, 2022); consolidation step 2 (2026): the wrappers of backends.jl.
# See docs/src/Algebra/index.md and docs/src/Algebra/Polynomials/index.md (the documentation) for the credits of the polynomial code.

"""
    alcyon.Algebra

Algebraic structures (`Operation`, `Semigroup`, `Monoid`, `Group`, `Ring`, `Field`), the number
symbols `NN, ZZ, QQ, RR, CC`, the polynomials of alcyon (`alcyon.Algebra.Polynomials`) and
rational generating functions (`RationalGeneratingFunction`). The
structures are thin wrappers of Nemo / AbstractAlgebra (see [`backend`](@ref)); `ZZ`, `QQ`,
`Group`, `Ring` and `Field` are public but not exported, because Nemo exports the same names.
"""
module Algebra

    # Nemo / AbstractAlgebra are imported, not `using`-ed: their names do not leak into alcyon
    import Nemo
    import AbstractAlgebra
    # Symbolics.jl (a dependency of alcyon): CallableRationalFunction (rational_functions.jl)
    import Symbolics

    include("structures.jl")
    include("symbols.jl")
    include("backends.jl")

    # alcyon.Algebra.Polynomials (src/Algebra/Polynomials)
    include("Polynomials/Polynomials.jl")

    # consolidation step 4: rational generating functions (sums of c x^a / Π (1 - x^b))
    import .Polynomials: evaluate
    include("rational_functions.jl")
    # concept-placement pass: count_monomials, laurent_polynomial, native_simplify_count,
    # load_rat_blackbox (from alcyon.Combinatorics)
    include("rational_function_simplification.jl")

    println("Using package Algebra.")
end
