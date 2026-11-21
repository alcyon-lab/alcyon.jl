# alcyon.Geometry.GFPolyhedraArithmetic: deprecated alias module (consolidation step 4).
#
# GFPolyhedraArithmetic (Betsani, Zafeirakis Zafeirakopoulos,
# https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic) was loaded as
# alcyon.Geometry.GFPolyhedraArithmetic (this file was its module file,
# packages/Geometry/GFPolyhedraArithmetic/src/GFPolyhedraArithmetic.jl, moved with git mv).
# Its code is now in:
#   * Benchmarks/RatParser.jl (and the signed parser of Code/becnhmarks/methods/BoT.jl) ->
#     packages/Combinatorics/latte.jl (one parser, producing alcyon.Algebra's
#     RationalGeneratingFunction; `evaluate` is alcyon.Algebra.evaluate);
#   * Code/Functions.jl -> packages/Algebra/Polynomials/sparse_interpolation.jl;
#   * Code/MatrixBOT.jl -> packages/Algebra/Polynomials/determinants.jl (formerly
#     sparse_determinants.jl; its `benortiwari` is in sparse_interpolation.jl). Its versions of
#     number_of_monomials_rank / generating_monomials / generating_coefficients were copies of
#     the sparse_interpolation.jl functions with another black-box convention; since the
#     reorganization by concept the library functions are used, and this alias module's
#     MatrixBOT keeps the old signatures as adapters;
#   * deprecated/Blackboxes.jl hypercube_brion, cone_sum -> packages/Combinatorics/generating_functions.jl.
# Benchmarks -> packages/Combinatorics/benchmarks/, Applications -> scripts/, deprecated/,
# Purgatory/, Code/G4.jl, Code/becnhmarks/ -> archive/ (not loaded). Data:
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
    using ..Combinatorics: split_depth0, strip_outer_parens, ATOM_RE, COEF_RE, parse_monomial,
        parse_signed_monomial, parse_rat, load_rat_blackbox, native_simplify_count,
        hypercube_brion, cone_sum
    using ...Algebra.Polynomials: binary_det, binary_det_recur, number_of_monomials_det,
        number_of_monomials_det2, number_of_monomials_rank, number_of_monomials_rank2,
        generating_monomials, generating_coefficients, number_of_monomials_bm_list,
        number_of_monomials_bm_list2, number_of_monomials_bm_pol, number_of_monomials_bm_pol2,
        number_of_monomials_bm_pol3, number_of_monomials_bm_pol4
    "RatParser's RatFunction is alcyon.Algebra.RationalGeneratingFunction"
    const RatFunction = RationalGeneratingFunction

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

# alcyon.LinearAlgebra.POGA: deprecated alias module (consolidation step 1), moved here from the
# end of packages/LinearAlgebra/polyhedral_omega.jl with that file (concept-placement pass,
# 2026); src/alcyon.jl binds it as alcyon.LinearAlgebra.POGA, its documented path.
"""
    alcyon.LinearAlgebra.POGA

Deprecated: the former module of POGA (İsmail Tapan; packages/LinearAlgebra/PolyhedralOmega).
Its names now live in alcyon.Combinatorics (PolyhedralOmega), alcyon.Geometry (the cones,
MacmahonLifting; `Cone` is `PolyhedralCone`) and alcyon.Symbolic (`Value`). This module only
re-exports them.
"""
module POGA
    using ...Symbolic: Value
    using ...Geometry: Ray, PolyhedralCone, CombinationOfCones, ComputeRationalFunction,
        ComputeRationalFunctionStr, MacmahonLifting, EliminateLastCoordinate, EliminateCoordinates,
        EnumerateFundamentalParallelepiped, substitute_cone, flip, isforward, primitive, vrep_matrix
    using ..Combinatorics: PolyhedralOmega
    "Deprecated name of `alcyon.Geometry.PolyhedralCone` (POGA's `Cone`)."
    const Cone = PolyhedralCone   # deprecated name
    export
        # Types
        Value,
        Ray,
        Cone,
        CombinationOfCones,
        # Functions
        ComputeRationalFunction,
        ComputeRationalFunctionStr,
        MacmahonLifting,
        EliminateLastCoordinate,
        EliminateCoordinates,
        EnumerateFundamentalParallelepiped,
        PolyhedralOmega
end
