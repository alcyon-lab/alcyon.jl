# Deprecated names and alias modules of alcyon.Combinatorics. Written by Zafeirakis
# Zafeirakopoulos (2026); the APIs kept are those of the alcyon skeleton (Sena Erdoğan, Zafeirakis
# Zafeirakopoulos) and GFPolyhedraArithmetic (Betsani, Zafeirakis Zafeirakopoulos), as noted at
# each definition. (The alias modules alcyon.LinearAlgebra.POGA and POGASymbolic of İsmail
# Tapan's Polyhedral Omega implementation, defined here until 2026, were removed by the owner's
# decision: Polyhedral Omega is `solve(::LinearSystem{ZZ,NN})`, polyhedral_omega.jl.)
#
# Compatibility names of the complexes (concept-placement pass, 2026). The complexes topic of
# this module, complexes.jl (the alcyon skeleton: AbstractComplex; `PolyhedralComplex`, since
# consolidation step 4 the name of Geometry's AbstractPolyhedralComplex), moved to alcyon.Geometry
# (src/Geometry/complexes.jl), where AbstractPolyhedralComplex <: AbstractComplex; the two
# names stay available here (the same bindings).
using ..Geometry: AbstractComplex, AbstractPolyhedralComplex
export AbstractComplex, PolyhedralComplex

# from packages/Combinatorics/complexes.jl (now src/Geometry/complexes.jl; concept-placement
# pass), alcyon skeleton (Sena Erdoğan, Zafeirakis Zafeirakopoulos)
"""    PolyhedralComplex  -- alcyon.Geometry.AbstractPolyhedralComplex (consolidation step 4; a compatibility name since the concept-placement pass)"""
const PolyhedralComplex = AbstractPolyhedralComplex

# alcyon.Geometry.GFPolyhedraArithmetic: deprecated alias module (consolidation step 4).
#
# GFPolyhedraArithmetic (Betsani, Zafeirakis Zafeirakopoulos,
# https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic) was loaded as
# alcyon.Geometry.GFPolyhedraArithmetic (this file was its module file,
# packages/Geometry/GFPolyhedraArithmetic/src/GFPolyhedraArithmetic.jl, moved with git mv).
# Its code is now in:
#   * Benchmarks/RatParser.jl (and the signed parser of Code/becnhmarks/methods/BoT.jl) ->
#     src/Combinatorics/latte.jl (one parser, producing alcyon.Algebra's
#     RationalGeneratingFunction; `evaluate` is alcyon.Algebra.evaluate);
#   * Code/Functions.jl -> src/Algebra/Polynomials/sparse_interpolation.jl;
#   * Code/MatrixBOT.jl -> src/Algebra/Polynomials/determinants.jl (formerly
#     sparse_determinants.jl; its `benortiwari` is in sparse_interpolation.jl). Its versions of
#     number_of_monomials_rank / generating_monomials / generating_coefficients were copies of
#     the sparse_interpolation.jl functions with another black-box convention; since the
#     reorganization by concept the library functions are used, and this alias module's
#     MatrixBOT keeps the old signatures as adapters;
#   * deprecated/Blackboxes.jl hypercube_brion, cone_sum -> src/Combinatorics/generating_functions.jl.
# Benchmarks -> benchmarks/Combinatorics/, Applications -> scripts/, deprecated/,
# Purgatory/, Code/G4.jl, Code/becnhmarks/ -> archive/ (not loaded; removed in the clean-up of
# 2026, they remain in the history). Data:
# data/GFPolyhedraArithmetic/. src/alcyon.jl binds this module as
# alcyon.Geometry.GFPolyhedraArithmetic (Geometry is loaded before Combinatorics).
"""
    alcyon.Geometry.GFPolyhedraArithmetic

Deprecated alias module (consolidation step 4) of GFPolyhedraArithmetic (Betsani, Zafeirakis
Zafeirakopoulos): the LattE parser (now alcyon.Combinatorics), the sparse interpolation and
MatrixBOT (now alcyon.Algebra.Polynomials). Its names are re-exported here; `parse_rat`
returns an `alcyon.Algebra.RationalGeneratingFunction` (use `nvars(rf)` for `rf.nvars`).
"""
module GFPolyhedraArithmetic
    import Nemo
    using ...Algebra: evaluate, nvars, RationalGeneratingFunction
    using ..Combinatorics: split_depth0, strip_outer_parens, ATOM_RE, COEF_RE,
        parse_signed_monomial, read_latte_rat, load_rat_blackbox, native_simplify_count,
        hypercube_brion, cone_sum
    using ...Algebra.Polynomials: binary_det, binary_det_recur, number_of_monomials_det,
        number_of_monomials_det2, number_of_monomials_rank, number_of_monomials_rank2,
        generating_monomials, generating_coefficients, number_of_monomials_bm_list,
        number_of_monomials_bm_list2, number_of_monomials_bm_pol, number_of_monomials_bm_pol2,
        number_of_monomials_bm_pol3, number_of_monomials_bm_pol4
    "RatParser's RatFunction is alcyon.Algebra.RationalGeneratingFunction"
    const RatFunction = RationalGeneratingFunction

    # GFPolyhedraArithmetic's names, defined here (concept-placement pass, 2026: moved from
    # src/Combinatorics/latte.jl, where they were compatibility names; original authors
    # Betsani and Zafeirakis Zafeirakopoulos, Benchmarks/RatParser.jl)
    """
        parse_monomial(s, nvars) -> exponents

    The exponent vector of a monomial `x[i]^e*…` (`"1"`: zero). From GFPolyhedraArithmetic,
    Benchmarks/RatParser.jl (it rejects coefficients; see `parse_signed_monomial`).
    """
    function parse_monomial(s::AbstractString, nvars::Int)
        c, e = parse_signed_monomial(s, nvars)
        c == 1 || error("could not parse monomial atom: unexpected coefficient $c in $s")
        return e
    end

    "`parse_rat(path)`: GFPolyhedraArithmetic's name of `alcyon.Combinatorics.read_latte_rat`."
    parse_rat(path::AbstractString) = read_latte_rat(path)

    "the former submodule MatrixBOT (Code/MatrixBOT.jl), now in alcyon.Algebra.Polynomials"
    module MatrixBOT
        import Nemo
        using ....Algebra.Polynomials: SymDet, find_det, alexprocess, benortiwari,
            generating_coefficients, sparse_determinant
        import ....Algebra.Polynomials
        # MatrixBOT's own versions of these two (copies of the sparse_interpolation.jl functions
        # with the black box `[f, data]` called as f(data, vars, point)) are gone since the
        # reorganization by concept; these adapters keep the old signatures and results
        """MatrixBOT's `number_of_monomials_rank([f, data], vars, t, zero_)` -> `(t, values, V)`"""
        number_of_monomials_rank(bb, vars, t = 50, zero_ = 1) =
            Polynomials.number_of_monomials_rank(pt -> bb[1](bb[2], vars, pt), length(vars), t, zero_)[1:3]
        """MatrixBOT's `generating_monomials(values, nvars)` -> `(exponents, roots)`"""
        generating_monomials(Values, nvars) =
            (r = Polynomials.generating_monomials(Values, _ -> 1, Polynomials.interpolation_points(nvars)); (r[1], r[3]))
    end
end
