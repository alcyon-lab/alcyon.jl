# alcyon.Algebra.Polynomials.RootIsolation (src/Algebra/Polynomials/RootIsolation): real root
# isolation of univariate polynomials and real solving of bivariate systems.
#   descartes.jl           Descartes' rule of signs with bisection (SLV port)
#   sturm.jl               Sturm sequences (h sabri; module SturmModule)
#   vincent.jl             continued fractions / VAS (h sabri; module VincentModule)
#   real_solving.jl        real solving into RootOf: solve_1, solve_2, solve_h_2 (SLV port)
#   milne.jl               Milne's volume function (Milne port, Zafeirakis Zafeirakopoulos)
# Not loaded, elsewhere in the tree: h sabri's benchmarks (benchmarks/Algebra/Polynomials/
# RootIsolation/), dataset generators (data/rootisolation/generators/,
# data/alcyon-lab-RootIsolation/generators/), plots and MPSolve scripts
# (scripts/Algebra/Polynomials/RootIsolation/); tests in test/Algebra/Polynomials/RootIsolation/.
# Authors: h sabri (RootIsolation: hsabri75/rootisolation and the alcyon-lab RootIsolation
# branch, src/RootIsolation.jl of the former subpackage is this file, moved with git mv); the
# SLV port (original Maple author not recorded); Zafeirakis Zafeirakopoulos (Milne, Maple
# original); consolidation step 2 (2026): one module on the polynomial types of
# alcyon.Algebra.Polynomials, the common interval format and `real_root_intervals`.
# See docs/src/Algebra/Polynomials/RootIsolation/index.md (the documentation).
#
# Loaded by Polynomials._load_root_isolation(), after alcyon.Arithmetic (the solvers return its
# real algebraic numbers, RootOf).

"""
    alcyon.Algebra.Polynomials.RootIsolation

Real root isolation, all on the polynomial types of `alcyon.Algebra.Polynomials`:

* [`descartes`](@ref), [`sturm`](@ref), [`vincent`](@ref): the real roots of a univariate
  polynomial as isolating intervals, in a common format (sorted, disjoint, `(r, r)` for an
  exact rational root, open `(a, b)` otherwise); [`real_root_intervals`](@ref)`(p; method)`.
* [`solve_1`](@ref): the real roots as real algebraic numbers (`alcyon.Arithmetic.RootOf`).
* [`solve_2`](@ref), [`solve_h_2`](@ref): real solutions of bivariate systems (SLV);
  [`solveMilne`](@ref): isolating boxes by Milne's volume function.
* The modules `SturmModule`, `VincentModule`, `PolynomialUtility` keep h sabri's API
  (`PolynomialUtility` is a compatibility module: h sabri's names for operations of
  `alcyon.Algebra.Polynomials`, e.g. the root bounds of `root_bounds.jl`).
"""
module RootIsolation

using Printf
import Polynomials as PolynomialsJL
using ..Polynomials
using ..Polynomials: PRS
using ..Polynomials.PRS: per        # exported here (it was defined in milne.jl)
import ...Algebra
import Nemo
using ....Arithmetic
using ....Arithmetic: _msort, compare_by_refinement_only

export descartes, sturm, vincent, real_root_intervals, isolate_real_roots, descartes_count,
       root_bound, sturm_sequence, count_real_roots
export solve_1, solve_2, solve_h_2
export solveMilne, computeVF, computeInitialBox, computePRS, subdiv2, per, computeVF_multires, MaxBoundRoots
# PolynomialUtility (h sabri's names of polynomial helpers) is a compatibility module since the
# reorganization by concept: defined in compat.jl (RootIsolationBranch.PolynomialUtility; the
# file polynomial_utility.jl is gone) and bound here by compat.jl after this module is loaded
export SturmModule, VincentModule, PolynomialUtility

include("descartes.jl")
include("real_solving.jl")
include("milne.jl")
include("sturm.jl")
include("vincent.jl")

const METHODS = (:descartes, :sturm, :vincent)

"""
    real_root_intervals(p; method = :descartes)

The real roots of the univariate polynomial `p` as isolating intervals: sorted, pairwise
disjoint, `(r, r)` for an exact rational root and the open interval `(a, b)` (rational
endpoints) for each other real root. `method` is `:descartes` (Descartes' rule of signs and
bisection, SLV port), `:sturm` (Sturm sequences, h sabri) or `:vincent` (continued fractions,
VAS, h sabri). All methods give one interval per distinct real root.
"""
function real_root_intervals(p::AbstractAlcyonPolynomial; method::Symbol = :descartes)
    method === :descartes && return descartes(p)
    method === :sturm && return sturm(p)
    method === :vincent && return vincent(p)
    throw(ArgumentError("unknown method $method; use one of $METHODS"))
end

# the legacy interval lists of Sturm / Vincent ([a, b], ±1//0) in the common format defined
# above (sorted; infinite endpoints replaced by the root bound)
# from src/Algebra/Polynomials/RootIsolation/sturm.jl (_normalize_intervals; consolidation
# step 2), moved here in the reorganization by concept: `sturm` and `vincent` both use it
function _normalize_intervals(ivs, u::UnivariatePolynomial)
    B = root_bound(u)
    fin(x) = iszero(denominator(x)) ? (x > 0 ? B : -B) : Rational{BigInt}(x)
    r = Tuple{Rational{BigInt},Rational{BigInt}}[]
    for iv in ivs
        a, b = fin(min(iv...)), fin(max(iv...))
        push!(r, (a, b))
    end
    return sort!(r)
end

end # module RootIsolation
