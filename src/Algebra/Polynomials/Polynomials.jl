# alcyon.Algebra.Polynomials (src/Algebra/Polynomials): the polynomial types of alcyon.
#   rings.jl          coefficient rings and the per-ring variable sets (cached polynomial rings)
#   multivariate.jl   MultivariatePolynomial (sparse, backed by Nemo / AbstractAlgebra)
#   univariate.jl     UnivariatePolynomial (dense, backed by Nemo / AbstractAlgebra)
#   root_bounds.jl    bounds on the roots of univariate polynomials (Cauchy, Kioustelidis, the
#                     positive-root bounds of the continued fraction method, root_bound)
#   numerical_roots.jl  numerical approximation of the complex roots (Aberth-Ehrlich; from the
#                     PTOPO port)
#   subresultants.jl  Sylvester matrix, subresultants, Sylvester-Habicht sequence and sign
#                     counts (module PRS)
#   conversions.jl    conversions to and from Nemo, AbstractAlgebra and Polynomials.jl
#   printing.jl       pretty printing
#   linear_recurrences.jl  the shortest linear recurrence of a sequence (Berlekamp–Massey,
#                     minimal polynomial; consolidation step 4, a file of its own since the
#                     reorganization by concept)
#   sparse_interpolation.jl  Ben-Or–Tiwari sparse interpolation, Hankel and Berlekamp–Massey
#                     monomial counts (GFPolyhedraArithmetic; consolidation step 4)
#   determinants.jl   determinants of polynomial matrices: bareiss_det (fraction free, SLV
#                     port) and by sparse interpolation (GFPolyhedraArithmetic's MatrixBOT;
#                     consolidation step 4; formerly sparse_determinants.jl)
#   RootIsolation/    alcyon.Algebra.Polynomials.RootIsolation (Descartes, Sturm, Vincent,
#                     bivariate solving, Milne); loaded after alcyon.Arithmetic, see below
#   compat.jl         the former module paths SLV, Milne, RootIsolationBranch (aliases)
# Authors: the SLV port (original Maple author not recorded; ported 2026 for alcyon) for the
# algorithms of multivariate.jl and subresultants.jl; h sabri (RootIsolation) for the
# polynomial transformations; consolidation step 2 (2026) for the types and the Nemo backend;
# Betsani and Zafeirakis Zafeirakopoulos (GFPolyhedraArithmetic) for the sparse interpolation.
# See docs/src/Algebra/Polynomials/index.md (the documentation).
#
# This submodule has the same name as the Polynomials.jl package. That is not a clash: an
# absolute `import Polynomials` always goes through the package loader and gets the external
# package (here as `PolynomialsJL`). Only code that refers to the bare name `Polynomials`
# inside alcyon.Algebra sees this submodule.

"""
    alcyon.Algebra.Polynomials

The polynomial types of alcyon, used by all alcyon code:

* [`UnivariatePolynomial`](@ref): a dense univariate polynomial in a named variable;
* [`MultivariatePolynomial`](@ref): a sparse polynomial in named variables.

Both are thin wrappers of a Nemo polynomial (coefficients in `QQ` or `ZZ`) or of an
AbstractAlgebra polynomial (any other coefficient ring), which does the arithmetic. Variables
are `Symbol`s. A polynomial lives in a polynomial ring determined by its coefficient ring and
its variable names; these rings are created on demand and cached (there is no global variable
registry). Polynomials in different rings are combined in the ring over the union of the
variables, so `polyvar(:x) + polyvar(:y)` just works.

Sparse interpolation of black boxes: `ben_or_tiwari`, `sparse_interpolation`,
`sparse_determinant` (and GFPolyhedraArithmetic's `number_of_monomials_*`); linear recurrences
of sequences: `berlekamp_massey`, `minimal_polynomial`.

Bounds on the roots of univariate polynomials: `cauchy_bound`, `cauchy_bound_II`,
`kioustelidis_bound`, `positive_root_bounds`, `root_bound`; their numerical approximation:
`complex_roots`.

The root-isolation algorithms are in `alcyon.Algebra.Polynomials.RootIsolation`; real
algebraic numbers, continued fractions and exact intervals in `alcyon.Arithmetic`.
"""
module Polynomials

import Nemo
import Primes                          # sparse interpolation (consolidation step 4)
import AbstractAlgebra
const AA = AbstractAlgebra
import Polynomials as PolynomialsJL      # the Polynomials.jl package (conversions only)
import LinearAlgebra as JuliaLinearAlgebra
import LinearAlgebra: normalize          # extended for polynomials (multivariate.jl), step 4
using Printf

const _Algebra = parentmodule(@__MODULE__)    # alcyon.Algebra
import ..Algebra: backend, QQRat     # QQRat: src/Algebra/symbols.jl

export AbstractAlcyonPolynomial, UnivariatePolynomial, MultivariatePolynomial, MPoly, UPoly,
       Polynomial, Univariate, Multivariate, SparsePolynomial, RationalFunction,
       coefficient_domain, exponent_domain, variables_kind, sparse_polyvar, terms,
       factorization, coprime_basis, FactoredRationalFunction, cyclotomic_form,
       generating_function_form, cyclotomic_kind, decompose, laurent_decompose, compose,
       complete_decomposition,
       PolynomialRing, polynomial_ring, polyvar, polyvars, gens
export vars, symbols, var, base_ring, degree, ldegree, coeff, coefficients, from_coefficients,
       lcoeff, leading_coefficient, constant_value, isconstant, subs, evaluate, derivative,
       divide_exact, divides, prem, rem_exact, resultant, discriminant, sylvester_matrix,
       subresultant, subresultants, content, primitive_part, numer, normalize, mgcd, normalize_fraction,
       squarefree_factorization, mobius_substitution,
       squarefree_part, is_squarefree, factor, taylor_shift, scale, reversal, reflection,
       sign_variations, univariate, multivariate, to_nemo, to_abstractalgebra, to_polynomials_jl
# bounds on the roots (root_bounds.jl, reorganization by concept)
export cauchy_bound, cauchy_bound_II, kioustelidis_bound, positive_root_bounds, root_bound
export complex_roots    # numerical_roots.jl
export PRS
# sparse interpolation (consolidation step 4); GFPolyhedraArithmetic's own function names
# (number_of_monomials_*, generating_monomials, ...) are public but not exported
export interpolation_points, ben_or_tiwari, sparse_interpolation, sparse_determinant
export berlekamp_massey, minimal_polynomial      # linear recurrences (linear_recurrences.jl)

"""
Supertype of the polynomial types of alcyon ([`UnivariatePolynomial`](@ref),
[`MultivariatePolynomial`](@ref)).
"""
abstract type AbstractAlcyonPolynomial end
# every alcyon polynomial broadcasts as a scalar (moved from multivariate.jl in the
# reorganization by concept: it is a method of the abstract type, not of one polynomial type)
Base.broadcastable(p::AbstractAlcyonPolynomial) = Ref(p)

# ---------------------------------------------------------------------------------------------
# The family Polynomial{C,E,V} (2026, Zafeirakis Zafeirakopoulos)

"""The tag of the univariate polynomials, the `V` of [`Polynomial`](@ref)`{C,E,V}`."""
abstract type Univariate end
"""The tag of the multivariate polynomials, the `V` of [`Polynomial`](@ref)`{C,E,V}`."""
abstract type Multivariate end

"""
    Polynomial{C,E,V}

The polynomials with coefficients in the domain `C`, exponents in the domain `E` and variables
`V` (`Univariate` or `Multivariate`), all as alcyon domain tags: e.g.
`Polynomial{QQ,NN,Univariate}`, `Polynomial{ZZ,NN,Multivariate}`, `Polynomial{QQ,ZZ,Multivariate}`
(Laurent polynomials), `Polynomial{QQ,Symbolic{ZZ},Univariate}` (symbolic exponents, such as
``x^n``). An abstract type; its concrete types are

* [`UnivariatePolynomial`](@ref)`{B,C} <: Polynomial{C,NN,Univariate}` and
  [`MultivariatePolynomial`](@ref)`{B,C} <: Polynomial{C,NN,Multivariate}`, wrappers of a Nemo /
  AbstractAlgebra polynomial of type `B` (exponents in `NN`);
* [`SparsePolynomial`](@ref)`{C,E,V}`, a list of terms, for the exponents that Nemo cannot hold
  (`ZZ`, `Symbolic{ZZ}`, ...) and coefficients such as `Symbolic{QQ}`.

[`RationalFunction`](@ref)`{C,E,V}` is the corresponding family of quotients. For other
AbstractAlgebra coefficient rings `C` is the Julia type of the coefficients.
"""
abstract type Polynomial{C,E,V} <: AbstractAlcyonPolynomial end

# the alcyon domain tag of a coefficient ring (the C of Polynomial{C,E,V})
_domain_tag(::Nemo.QQField) = _Algebra.QQ
_domain_tag(::Nemo.ZZRing) = _Algebra.ZZ
_domain_tag(::Nemo.QQBarField) = _Algebra.AA
_domain_tag(::Nemo.RealField) = _Algebra.RR
_domain_tag(::Nemo.ComplexField) = _Algebra.CC
_domain_tag(::AA.Rationals{BigInt}) = _Algebra.QQ
_domain_tag(::AA.Integers{BigInt}) = _Algebra.ZZ
_domain_tag(R) = AA.elem_type(R)
_coefficient_tag(p) = _domain_tag(AA.base_ring(p))

"""
    coefficient_domain(p) / exponent_domain(p) / variables_kind(p)

The parameters `C`, `E`, `V` of a [`Polynomial`](@ref)`{C,E,V}` (or of a
[`RationalFunction`](@ref)`{C,E,V}`).
"""
coefficient_domain(::Polynomial{C,E,V}) where {C,E,V} = C
exponent_domain(::Polynomial{C,E,V}) where {C,E,V} = E
variables_kind(::Polynomial{C,E,V}) where {C,E,V} = V
@doc (@doc coefficient_domain) exponent_domain
@doc (@doc coefficient_domain) variables_kind

include("rings.jl")
include("multivariate.jl")
include("univariate.jl")
include("root_bounds.jl")      # reorganization by concept: the root bounds, one copy each
include("numerical_roots.jl")  # reorganization by concept: complex_roots (from the PTOPO port)
include("subresultants.jl")
include("conversions.jl")
include("printing.jl")
# consolidation step 4: sparse interpolation (Ben-Or–Tiwari, Berlekamp–Massey) and determinants
# of polynomial matrices by sparse interpolation, from GFPolyhedraArithmetic (Betsani, Zafeirakis
# Zafeirakopoulos); determinants.jl also holds the fraction-free bareiss_det (SLV port)
include("linear_recurrences.jl")   # Berlekamp–Massey (reorganization by concept)
include("sparse_interpolation.jl")
include("determinants.jl")    # bareiss_det (used by resultant and subresultant at run time) too
# 2026: the polynomials with exponents that Nemo cannot hold (symbolic, negative) and the
# rational functions of the family Polynomial{C,E,V}
include("sparse_polynomials.jl")
include("fractions.jl")

# The root-isolation algorithms (RootIsolation/) return real algebraic numbers of
# alcyon.Arithmetic, which itself needs the polynomial types above. So they are loaded in a
# second stage, by src/alcyon.jl after alcyon.Arithmetic, into this module:
#   alcyon.Algebra.Polynomials.RootIsolation, and the aliases of compat.jl.
"""
    _load_root_isolation()

Second loading stage of this module (called once by `src/alcyon.jl`, after
`alcyon.Arithmetic`): includes `RootIsolation/RootIsolation.jl` and `compat.jl`.
"""
function _load_root_isolation()
    Base.include(@__MODULE__, joinpath(@__DIR__, "RootIsolation", "RootIsolation.jl"))
    Base.include(@__MODULE__, joinpath(@__DIR__, "compat.jl"))
    # 2026: the algorithms on symbolic polynomials (exponents in the parameters), which need
    # the symbolic values of alcyon.Arithmetic: gcd, factorization, simplification
    Base.include(@__MODULE__, joinpath(@__DIR__, "symbolic_factorization.jl"))
    Base.include(@__MODULE__, joinpath(@__DIR__, "factored_fractions.jl"))   # the factored forms
    Base.include(@__MODULE__, joinpath(@__DIR__, "decomposition.jl"))        # functional decomposition
    return nothing
end

end # module Polynomials
