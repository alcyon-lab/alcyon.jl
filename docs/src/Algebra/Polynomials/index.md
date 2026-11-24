# Polynomials

```@meta
CurrentModule = alcyon.Algebra.Polynomials
```

`alcyon.Algebra.Polynomials` (`src/Algebra/Polynomials/`) holds the polynomial types of
alcyon, used by all alcyon code.

| File / folder | Contents |
|---|---|
| `rings.jl` | coefficient rings, [`PolynomialRing`](@ref), [`polynomial_ring`](@ref), [`polyvar`](@ref); the ring cache |
| `multivariate.jl` | [`MultivariatePolynomial`](@ref) and its operations; [`normalize_fraction`](@ref) (lowest terms of a fraction in one variable) and [`mobius_substitution`](@ref) (the homogenized linear fractional substitution), from the PTOPO port (reorganization by concept) |
| `univariate.jl` | [`UnivariatePolynomial`](@ref) and its operations |
| `sparse_polynomials.jl` | [`SparsePolynomial`](@ref)`{C,E,V}`: polynomials as lists of terms, for the exponents Nemo cannot hold (symbolic `Symbolic{ZZ}`, negative `ZZ`) and symbolic coefficients; [`sparse_polyvar`](@ref), [`terms`](@ref), conversions to and from the Nemo-backed types (2026) |
| `fractions.jl` | [`RationalFunction`](@ref)`{C,E,V}`: quotients of polynomials of the family, `num // den`, arithmetic, evaluation, `simplify` (2026) |
| `symbolic_factorization.jl` | symbolic polynomials (exponents in the parameters): `gcd`, [`factorization`](@ref) / `factor`, `squarefree_factorization`, `divide_exact`, `simplify` of their rational functions, by Watt's extension algorithms (`method = :binomial` or `:sparse`); symbolic powers of integer coefficients through [`coprime_basis`](@ref) (factor refinement). Second loading stage (2026) |
| `factored_fractions.jl` | [`FactoredRationalFunction`](@ref): `factor(r; form)` with `form = :irreducible`, `:cyclotomic` ([`cyclotomic_form`](@ref), [`cyclotomic_kind`](@ref)) or `:generating_function` ([`generating_function_form`](@ref)), and `simplify` of the factored form. Second loading stage (2026) |
| `decomposition.jl` | functional decomposition `f = g ∘ h`: [`decompose`](@ref), [`laurent_decompose`](@ref) (Laurent polynomials), [`compose`](@ref), [`complete_decomposition`](@ref) (Watt). Second loading stage (2026) |
| `numerical_roots.jl` | [`complex_roots`](@ref): numerical approximation of all complex roots (Aberth-Ehrlich in `BigFloat`; from the PTOPO port, reorganization by concept) |
| `root_bounds.jl` | bounds on the roots of univariate polynomials: [`cauchy_bound`](@ref), [`cauchy_bound_II`](@ref), [`kioustelidis_bound`](@ref), [`positive_root_bounds`](@ref), [`root_bound`](@ref) (h sabri's `Kioustelidis_Float`, `cauchyI_Float`, `cauchyII_Float`, `PLB`, `PUB` and the SLV port's `root_bound`, one copy each; reorganization by concept) |
| `subresultants.jl` | [`sylvester_matrix`](@ref), [`subresultant`](@ref), [`subresultants`](@ref), module `PRS` (`StHa`: Sylvester-Habicht sequence; `Var`, `per`: sign variations and permanences) |
| `conversions.jl` | [`to_nemo`](@ref), [`to_abstractalgebra`](@ref), [`to_polynomials_jl`](@ref) and the constructors from Nemo / AbstractAlgebra / Polynomials.jl |
| `printing.jl` | pretty printing |
| `linear_recurrences.jl` | the shortest linear recurrence of a sequence: [`berlekamp_massey`](@ref), [`minimal_polynomial`](@ref) (consolidation step 4; in `sparse_interpolation.jl` until the reorganization by concept) |
| `sparse_interpolation.jl` | sparse interpolation of black boxes (consolidation step 4, from GFPolyhedraArithmetic): [`ben_or_tiwari`](@ref), [`sparse_interpolation`](@ref), [`interpolation_points`](@ref); GFPolyhedraArithmetic's `number_of_monomials_det`/`_det2`/`_rank`/`_rank2` (Hankel determinants and ranks), `number_of_monomials_bm_list`/`_list2`/`_pol`…`_pol4` (Berlekamp–Massey), `generating_monomials`, `generating_coefficients`, `binary_det`, `benortiwari` (MatrixBOT's Ben-Or–Tiwari with a known number of terms) (public, not exported) |
| `determinants.jl` | determinants of polynomial matrices: [`bareiss_det`](@ref) (fraction free, of a matrix of alcyon polynomials; SLV port) and by sparse interpolation (of a matrix of Nemo / AbstractAlgebra polynomials; GFPolyhedraArithmetic's MatrixBOT): [`sparse_determinant`](@ref), `find_det`, `SymDet`, `alexprocess` (formerly `sparse_determinants.jl`) |
| `RootIsolation/` | [`alcyon.Algebra.Polynomials.RootIsolation`](RootIsolation/index.md): Descartes, Sturm, Vincent, bivariate solving, Milne |
| `compat.jl` | deprecated alias modules `SLV`, `Milne`, `RootIsolationBranch` (the former module paths, see [Deprecated aliases](../../user-guide/deprecated.md)) |
| `test/Algebra/Polynomials/` | tests of the types (`runtests.jl`), of the sparse interpolation (`sparse_interpolation.jl`) and of the family `Polynomial{C,E,V}`, the sparse polynomials and the rational functions (`polynomial_family.jl`) |

## Design

Two types, both thin wrappers of a backend polynomial `p.p` that does the arithmetic:

* `UnivariatePolynomial{E}`: dense, one named variable; backend a Nemo `QQPolyRingElem` /
  `ZZPolyRingElem` (FLINT's dense polynomials) or an AbstractAlgebra `PolyRingElem`.
* `MultivariatePolynomial{E}`: sparse, named variables; backend a Nemo `QQMPolyRingElem` /
  `ZZMPolyRingElem` (FLINT, lex order) or an AbstractAlgebra `MPolyRingElem`.

Why two types and not one: root isolation (Descartes, Sturm, Vincent, continued fractions, the
defining polynomials of real algebraic numbers) works on dense univariate polynomials with
Taylor shifts, reversals, evaluations at rationals and gcds, where FLINT's dense univariate
type is much faster than a sparse multivariate one; elimination (resultants, subresultants,
Sylvester-Habicht sequences, bivariate solving, PTOPO) needs sparse multivariate polynomials.
The two interoperate: mixed arithmetic gives a `MultivariatePolynomial`, `univariate(p)` and
`multivariate(u)` convert, and every operation exists for both where it makes sense.

Variables and rings: a polynomial lives in the polynomial ring given by its coefficient ring
and variable names (`symbols(p)`); `vars(p)` are the variables that occur. Rings are created on
demand and cached by (coefficient ring, variables), with no module-global variable registry:
`polyvar(:x) + polyvar(:y)` is computed in the ring `QQ[x, y]`, rings with different (or
differently ordered) variables coexist, and results do not depend on the order in which rings
were created. Polynomials of two rings are combined in the larger one if it contains the other,
otherwise in the ring over the sorted union of the variables; ZZ and QQ combine over QQ.
Coefficients are returned as Julia numbers (`Rational{BigInt}` / `BigInt`) for QQ / ZZ.

Coefficient rings: alcyon's `QQ`, `ZZ` (or `Ring`/`Field` wrappers), Nemo / AbstractAlgebra
rings (e.g. `Nemo.GF(7)`), `Rational`, `Integer`.

```julia
using alcyon, alcyon.Algebra.Polynomials
x, y = polyvar(:x), polyvar(:y)
resultant(x^2 + y^2 - 1, x - y, :y)        # 2*x^2 - 1
R, (a, b) = polynomial_ring(alcyon.Algebra.ZZ, [:a, :b])
u = UnivariatePolynomial([-2, 0, 1], :t)   # t^2 - 2
squarefree_factorization(u^2 * (u - 1))    # [(t^2 - 3, 1), (t^2 - 2, 2)]
taylor_shift(u, 1)                         # t^2 + 2*t - 1
to_nemo(u), to_polynomials_jl(u)
```

Operations: `+ - * ^`, `/` and `//` by scalars, `degree`, `ldegree`, `coeff`, `coefficients`,
`lcoeff`, `leading_coefficient`, `constant_value`, `derivative`, `evaluate` / `u(x)` (exact at
rationals, also at floats and at `alcyon.Arithmetic.Interval`s), `subs`, `divide_exact`,
`divides`, `divrem`, `prem`, `rem_exact`, `gcd`, `lcm`, `content`, `primitive_part`, `numer`,
`squarefree_factorization`, `squarefree_part`, `is_squarefree`, `factor`, `resultant`,
`discriminant`, `sylvester_matrix`, `subresultant`, `subresultants`, `PRS.StHa`,
`taylor_shift`, `scale`, `reversal`, `reflection`, `sign_variations`; `normalize` (integer
coefficients, content 1, positive leading coefficient), `content(p, v)` (content with respect
to a variable) and `mgcd` (normalized gcd), from the PTOPO port (Christina Katsamaki's Maple
package; `mgcd` was written for the Julia port), moved from `packages/Geometry/curves.jl` in
consolidation step 4. The method of `normalize` for `UnivariatePolynomial` is the SLV port's `uprim`
(formerly `alcyon.Arithmetic._uprim`, moved in the reorganization by concept). Also from the
PTOPO port, moved from `src/Geometry/Curves/parametric_curves.jl` in the reorganization by
concept: `normalize_fraction` (was `_reduce`), `mobius_substitution` (was `_homsubs`, now for
any linear fractional map; `taylor_shift`, `scale`, `reversal`, `reflection` are its special
cases) and `complex_roots` (was `_complex_roots`). Root bounds: `cauchy_bound`,
`cauchy_bound_II`, `kioustelidis_bound`, `positive_root_bounds`, `root_bound`.

## The family `Polynomial{C,E,V}`

Every polynomial of alcyon is a [`Polynomial`](@ref)`{C,E,V}`: coefficients in the domain `C`,
exponents in the domain `E`, variables `V` ([`Univariate`](@ref) or [`Multivariate`](@ref)), with
the domains as alcyon's tags (`ZZ`, `QQ`, `RR`, `AA`, `NN` of `alcyon.Algebra`, the symbolic
values `Symbolic{D}` of `alcyon.Arithmetic`). It is an abstract type, so code can dispatch on
any part of it, e.g. `f(p::Polynomial{C,NN}) where {C}` or `g(p::Polynomial{QQ,<:Symbolic})`.

| Concrete type | In the family | For |
|---|---|---|
| `UnivariatePolynomial{B,C}` | `Polynomial{C,NN,Univariate}` | dense univariate polynomials, a Nemo / AbstractAlgebra polynomial of type `B` |
| `MultivariatePolynomial{B,C}` | `Polynomial{C,NN,Multivariate}` | sparse multivariate polynomials, Nemo / AbstractAlgebra |
| `SparsePolynomial{C,E,V}` | `Polynomial{C,E,V}` | exponents Nemo cannot hold: symbolic (`E = Symbolic{ZZ}`, e.g. ``x^n``), negative (`E = ZZ`, Laurent polynomials); symbolic coefficients (`C = Symbolic{QQ}`) |

The coefficient domain of a Nemo-backed polynomial follows from its ring (`QQ`, `ZZ`, `AA` for
`QQBarField`, `RR`, `CC`; the Julia element type for other AbstractAlgebra rings);
`coefficient_domain(p)`, `exponent_domain(p)`, `variables_kind(p)` give the parameters. The
backend type stays the first parameter of the two Nemo-backed types, so
`UnivariatePolynomial{Nemo.QQPolyRingElem}` keeps its meaning.

[`RationalFunction`](@ref)`{C,E,V}` is the family of quotients `num // den` of two polynomials
with the same `C` and `E` (a univariate and a multivariate polynomial, or univariate
polynomials in different variables, give `Multivariate`).

```julia
using alcyon
using alcyon.Algebra.Polynomials: sparse_polyvar, UnivariatePolynomial, simplify
using alcyon.Arithmetic: Symbolic, substitute
using alcyon.Algebra: ZZ
x = sparse_polyvar(:x; exponents = Symbolic{ZZ})    # a Polynomial{QQ,Symbolic{ZZ},Univariate}
p = x^Symbolic{ZZ}(:n) - 1                          # x^n - 1
x^Symbolic{ZZ}(:n) * x == x^Symbolic{ZZ}(:(n + 1))  # true: the exponents in their affine normal form
g = p // (x - 1)                                    # a RationalFunction{QQ,Symbolic{ZZ},Univariate}
substitute(g, :n => 4)(2)                           # 15//1
UnivariatePolynomial(substitute(p, :n => 3))        # x^3 - 1, a UnivariatePolynomial{Nemo.QQPolyRingElem,QQ}
L = sparse_polyvar(:y; exponents = ZZ)              # Laurent: (L^-1 + L) * L == L^2 + 1
u = UnivariatePolynomial([0, 1])
simplify((u^2 - 1) // (u - 1))                      # (x + 1) // (1)
```

The symbolic values are defined in `alcyon.Arithmetic`, which is loaded after this module: the
sparse polynomials are generic in their exponent and coefficient types, and Arithmetic adds the
methods for `Symbolic` values (the affine normal form of the exponents, `substitute`,
`issymbolic`). Rational functions are not reduced automatically; `simplify` divides out the gcd
for exponents in `NN`. (The rational generating functions of `alcyon.Algebra`, sums of
`c x^a / Π (1 - x^b)`, are a separate representation.)

## Symbolic polynomials: gcd, factorization, factored forms, decomposition

The polynomials with symbolic exponents (Watt's *symbolic polynomials*: exponents that are
integer-valued polynomials in parameters; the affine ones, `AffineSymbolic{ZZ}`, are the case of
Polyhedral Omega with a symbolic right-hand side) form a unique factorization domain in which
monomials are units [DBLP:conf/dagstuhl/Watt06a](@cite). The algorithms (the second loading
stage of this module, since they need the symbolic values of `alcyon.Arithmetic`):

| | Method | Reference |
|---|---|---|
| `gcd`, `factorization`, `factor`, `squarefree_factorization`, `divide_exact`, `simplify` | the extension algorithm: the exponents in the binomial basis (fixed divisors explicit), each power `x^C(n,j)` a new variable, Nemo, back (`method = :binomial`, default); or `x ↦ X^((d!)^p)` with power-basis monomials as new variables and regrouping of the factors (`method = :sparse`) | Watt, *Two Families of Algorithms for Symbolic Polynomials* (2006); Watt, *Symbolic Polynomials with Sparse Exponents* (2008) |
| symbolic powers of integer coefficients (`16^n - 81^m`) | a coprime basis of the bases (factor refinement, integer gcds and roots only), its powers as new variables | Watt (2006); Bach, Driscoll, Shallit, *Factor refinement* (1993) |
| `factor(r; form)`, `simplify` | the irreducible factors of numerator and denominator; the cyclotomic polynomials of monomials recognized; the denominator as binomials `1 - x^a` | (this module) |
| `decompose`, `complete_decomposition` | Laurent polynomials: the two-ended algorithm (leading and trailing coefficients, triangular systems), multivariate by a weight vector; symbolic polynomials: Algorithm 1 (a monomial inner factor, or `X ↦ X^L` and the powers as new variables) | Watt, *Algorithms for the Functional Decomposition of Laurent Polynomials* (2009); Kozen, Landau (1989); Zieve (2007); Watt, *Functional Decomposition of Symbolic Polynomials* (2008) |

The results are *uniform*: valid for every value of the parameters, and maximal with that
property (Watt's maximal uniform gcd and factorization): `x^n - 1` is irreducible although it
factors for every particular `n`, and `(x^n - y^n)/(x - y)` (a symbolic number of terms) is
not simplified. Malenfant's comparison (MSc thesis, Western Ontario, 2007) found the
extension (change of basis) method the fastest; the projection (evaluation and interpolation)
methods of Watt's paper are not implemented.

```julia
using alcyon
const P = alcyon.Algebra.Polynomials
using alcyon.Arithmetic: AffineSymbolic, substitute
using alcyon.Algebra: ZZ
x = P.sparse_polyvar(:x; exponents = AffineSymbolic{ZZ})
y = P.sparse_polyvar(:y; exponents = AffineSymbolic{ZZ})
n = AffineSymbolic{ZZ}(:n)
P.factor(x^AffineSymbolic{ZZ}(:(2n)) - y^AffineSymbolic{ZZ}(:(2n)))    # [(x^n - y^n, 1), (x^n + y^n, 1)]
gcd(x^AffineSymbolic{ZZ}(:(2n)) - 1, x^AffineSymbolic{ZZ}(:(3n)) - 1)  # x^n - 1
r = x^n // (1 - x^n) + 1 // (1 - x^AffineSymbolic{ZZ}(:(2n)))
F = P.factor(r; form = :generating_function)                           # numerator / (1 - x^(2n)) · (1 - x^n)
P.simplify(F)                                                          # (x^n + 1 + …) / (1 - x^(2n)), common factors cancelled
P.factor(r; form = :cyclotomic)                                        # … / (Φ_1(x^n) · Φ_2(x^n) …)
P.decompose(x^AffineSymbolic{ZZ}(:(2n)) + 3x^n + 1)                    # (x^2 + 3x + 1, x^n)
```

## Sparse interpolation

`ben_or_tiwari(blackbox, n)` recovers a sparse (Laurent) polynomial in `n` variables from exact
values `blackbox(pt)` at the powers `(p_1^i, …, p_n^i)` of the first primes: the number of
monomials by Berlekamp–Massey (or Hankel determinants), the monomials as the roots of the
minimal polynomial (prime factorizations give the exponents; rational roots give negative
exponents), the coefficients from a transposed Vandermonde system
([DBLP:conf/stoc/Ben-OrT88](@cite), [DBLP:journals/tit/Massey69](@cite)).
`sparse_interpolation(blackbox, vars)` returns a `MultivariatePolynomial{Nemo.QQMPolyRingElem,QQ}`. [`alcyon.Algebra`](../index.md)
uses it to simplify generating functions of polytopes (`count_monomials`, `laurent_polynomial`,
`rational_function_simplification.jl`).
The functions of GFPolyhedraArithmetic are unchanged apart from qualified Nemo calls (and, since
the reorganization by concept, without the progress output of `number_of_monomials_rank`);
MatrixBOT's bugs were fixed (see the header of `determinants.jl`), and its copies of
`number_of_monomials_rank` / `generating_monomials` are replaced by those of
`sparse_interpolation.jl`.

## Credits

- **SLV port** (Julia port, 2026, of the Maple library SLV; no author is recorded in its source
  files; taken from the copies in https://github.com/zafeirakopoulos/milne and
  https://github.com/zafeirakopoulos/PTOPO): the API and the algorithms of `multivariate.jl`
  (`prem`, `rem_exact`; formerly `SLV/src/poly.jl`) and `subresultants.jl` (`PRS`, Bareiss
  determinants, Sylvester matrix, determinantal subresultants; formerly `SLV/src/subres.jl` and
  `poly.jl`), the dense univariate helpers replaced by `univariate.jl` (`SLV/src/upoly.jl`),
  printing.
- **Betsani** (git name; the email suggests Eugenia Betsani) and **Zafeirakis Zafeirakopoulos**:
  GFPolyhedraArithmetic (https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic),
  `Code/Functions.jl` and `Code/MatrixBOT.jl`, now `sparse_interpolation.jl` and
  `determinants.jl` (moved with `git mv` in consolidation step 4; `determinants.jl` was
  `sparse_determinants.jl` until the reorganization by concept, which moved `bareiss_det` of
  the SLV port into it and MatrixBOT's `benortiwari` into `sparse_interpolation.jl`).
- **h sabri** (RootIsolation): the polynomial transformations (`transformation`,
  `revPolynomial`, `minusPolynomial` of `PolynomialUtility.jl`), now `taylor_shift`,
  `reversal`, `reflection`; the root bounds of `PolynomialUtility.jl` (Kioustelidis, Cauchy,
  `PLB`/`PUB`), now in `root_bounds.jl`.
- Consolidation step 2 (2026): the types, the Nemo / AbstractAlgebra backend, the ring cache,
  conversions. The SLV port itself (`solve_1`, `solve_2`, `RootOf`, ...) is now split between
  [`RootIsolation`](RootIsolation/index.md) and [`alcyon.Arithmetic`](../../Arithmetic/index.md); its notes follow.

## The SLV port (notes of its README)

SLV is a Maple library for real algebraic numbers and exact real solving (univariate
polynomials and bivariate systems). Sources: `SLV/{SLV,rootof,subres,INTERVALs,IntervalPow}.mpl`
of https://github.com/zafeirakopoulos/milne and the newer copy of
https://github.com/zafeirakopoulos/PTOPO (2021-2024; it adds `solve_h_2`, raises an error in
`sign_at_2` for constant input and warns in `compute_rational_in_between`); the port is based
on the PTOPO copy and so contains both versions. Ported on 2026-11-20. Where its parts are now:
polynomials here; `solve_1`, `solve_2`, `solve_h_2` in `RootIsolation/`; `RootOf`, `compare`,
`sign_at_1`, `sign_at_2`, `Interval` in `alcyon.Arithmetic`. `alcyon.Algebra.Polynomials.SLV`
re-exports all of them. Its tests are `test/Algebra/Polynomials/RootIsolation/slv.jl`.

### What was ported

| Maple | Julia |
|---|---|
| `rootof` module (poly, J, sJ, mult, other, refine, get_*, set_var, is_rational, display) | `RootOf` struct + `rootof`, `refine!`, `refine_once!`, `get_*`, `set_var!`, `is_rational`, `SLV.display` |
| `SLV:-sign_at_1`, `sign_at_2`, `compare`, `is_leq/is_equal/is_geq`, `is_in_list`, `solve_1`, `solve_2`, `solve_h_2`, `compute_rational_in_between`, `print_list_algnum_1/2`, `fdisplay_1/2` | same names |
| local `compare_rootof_rational`, `compare_by_refinement_only(_2)`, `sgn_intvl`, `copy_rootof`, ... | same names (not exported) |
| `PRS:-Var`, `PRS:-StHa`, `PRS:-display` (subres.mpl) | `SLV.PRS.Var`, `SLV.PRS.StHa`, `SLV.PRS.display` |
| `INTERVALs`/`IntervalPow` (`evalr` range arithmetic) | `Interval` with `+ - *` and exact `^`; `ieval` |

Maple kernel functionality that SLV relies on was rewritten in the port's `src/poly.jl` and
`src/upoly.jl` (since consolidation step 2: the polynomial types of this module, backed by
Nemo): sparse multivariate polynomials, `subs`, `coeff`, `prem`, exact `divide`,
resultants (Bareiss determinant of the Sylvester matrix), determinantal subresultants,
univariate gcd, square-free factorisation, and real-root isolation (Descartes' rule of signs
with bisection).

### Differences from the Maple code

- **Factorisation.** `solve_1` uses a square-free factorisation plus exact
  extraction of the rational roots, not Maple's `factors` into irreducibles.
  So a `RootOf` polynomial is square-free with no rational roots, but may be
  reducible. All the algorithms (gcd tests, interval refinement) only need it to
  be square-free. Rational roots are returned with `J = [r, r]`.
  Multiplicities are the real ones. The Maple code passes the factor index `m`
  instead of the multiplicity for linear factors, which is a bug.
- **Root isolation.** Maple's `RootFinding[Isolate]` is replaced by a
  Descartes/bisection isolator, so the isolating intervals differ.
- **`solve_2`.** Maple isolates boxes with `RootFinding[Isolate]` and then
  matches them with the factors of the resultants. The port takes the real roots
  of both resultants and keeps the pairs `(alpha, beta)` where both equations
  vanish, checked exactly with `sign_at_2` (the grid method). Results are sorted
  lexicographically with `compare`. The Maple comparator
  `compare_by_refinement_only_2` is ported but not used, because it does not
  terminate on solutions with equal x-coordinates.
- **`sign_at_2`, exact step.** The interval-arithmetic phase is kept. Maple's
  final step evaluates a `RegularChains` subresultant chain at the endpoints of
  `sJ` (a Cauchy-index count). The port replaces it with an exact zero test:
  `gcd(P_alpha(x), f(x, beta))` is computed as the first subresultant whose
  principal coefficient does not vanish at `beta`, and the test checks whether
  that gcd changes sign on alpha's isolating interval. If it does not, intervals
  are refined until interval arithmetic gives the sign. The answer is exact
  either way.
- `sign_at_1` divides by the *positive* content. Maple's `content` may carry a
  sign. Loops that Maple caps at 100 iterations run until they finish; they
  terminate because the zero case is excluded first.
- `compare_rootof_rational` returns 0 instead of raising an error when the
  rational is a root. `refine_once!` collapses the interval to a point if a
  midpoint is a root. `compare` does not require both numbers to use the same
  variable name.
- `sign_at_2` returns the sign of a constant instead of raising an error.
- The transcendental functions of `INTERVALs.mpl` (sin, exp, ...) are not ported
  (SLV does not use them). Printing goes through `Printf`.

## API

```@docs
Main.alcyon.Algebra.Polynomials
Main.alcyon.Algebra.Polynomials.PRS
```

```@autodocs
Modules = [Main.alcyon.Algebra.Polynomials, Main.alcyon.Algebra.Polynomials.PRS]
Filter = t -> !(t isa Module)
```
