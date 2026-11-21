# Deprecated names and alias modules of alcyon.Combinatorics. Written by Zafeirakis
# Zafeirakopoulos (2026); the APIs kept are those of the alcyon skeleton (Sena Erdoğan, Zafeirakis
# Zafeirakopoulos), GFPolyhedraArithmetic (Betsani, Zafeirakis Zafeirakopoulos) and POGA /
# POGASymbolic (İsmail Tapan), as noted at each definition.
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

# alcyon.LinearAlgebra.POGASymbolic: deprecated alias module (concept-placement pass, 2026).
# POGASymbolic (İsmail Tapan, POGA's `symbolic.jl` branch; packages/LinearAlgebra/POGASymbolic,
# later packages/Combinatorics/POGASymbolic) was the same algorithm as Polyhedral Omega with
# Symbolics.jl output; it is merged into PolyhedralOmega (`output = :symbolics`,
# polyhedral_omega.jl), its CallableRationalFunction is in alcyon.Algebra and its Num
# substitution in alcyon.Geometry (cones.jl). This module keeps its old API (its PolyhedralOmega
# returns Symbolics.jl output by default); src/alcyon.jl binds it as
# alcyon.LinearAlgebra.POGASymbolic.
"""
    alcyon.LinearAlgebra.POGASymbolic

Deprecated alias module: POGASymbolic (İsmail Tapan), Polyhedral Omega with Symbolics.jl
output, is `alcyon.Combinatorics.PolyhedralOmega(A, b; output = :symbolics)` since the
concept-placement pass (2026). `POGASymbolic.PolyhedralOmega(A, b)` returns a
`CallableRationalFunction` (`alcyon.Algebra`), with an objective the `to_expression`s; the
cone names are re-exported from `alcyon.Geometry` (`Cone` is `PolyhedralCone`). Input entries
are converted to `alcyon.Symbolic.Value` (Symbolics `Num` coefficients in `A`, `b` are not
supported).
"""
module POGASymbolic
    import Symbolics           # `POGASymbolic.Symbolics`, as when the module did `using Symbolics`
    using ...Geometry: Ray, PolyhedralCone, CombinationOfCones, ComputeRationalFunction,
        ComputeRationalFunctionStr, MacmahonLifting, EliminateLastCoordinate, EliminateCoordinates,
        EnumerateFundamentalParallelepiped, substitute_cone
    using ...Algebra: CallableRationalFunction
    import ..Combinatorics

    "Deprecated name of `alcyon.Geometry.PolyhedralCone` (POGASymbolic's `Cone`)."
    const Cone = PolyhedralCone   # deprecated name

    """
        POGASymbolic.PolyhedralOmega(A, b; rf_as_string = false) -> (cones, fpps, rf)
        POGASymbolic.PolyhedralOmega(A, b, f, values; rf_as_string = false) -> (cones, fpps, rfs)

    Deprecated: `alcyon.Combinatorics.PolyhedralOmega(...; output = :symbolics)` (or
    `output = :string` with `rf_as_string`).
    """
    PolyhedralOmega(A::Matrix{<:Number}, b::Vector{<:Number}; rf_as_string::Bool = false) =
        Combinatorics.PolyhedralOmega(A, b; output = rf_as_string ? :string : :symbolics)
    PolyhedralOmega(A::Matrix{<:Number}, b::Vector{<:Number}, f::Vector{<:Number}, values::Vector{<:Number};
                    rf_as_string::Bool = false) =
        Combinatorics.PolyhedralOmega(A, b, f, values; output = rf_as_string ? :string : :symbolics)

    export
        # Types
        Ray,
        PolyhedralCone,
        Cone,
        CombinationOfCones,
        CallableRationalFunction,
        # Functions
        ComputeRationalFunction,
        ComputeRationalFunctionStr,
        MacmahonLifting,
        EliminateLastCoordinate,
        EliminateCoordinates,
        EnumerateFundamentalParallelepiped,
        PolyhedralOmega
end
