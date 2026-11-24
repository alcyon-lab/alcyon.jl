# Delegation of alcyon's algebraic structures to Nemo / AbstractAlgebra. Part of alcyon.Algebra.
# Written in consolidation step 2 (2026), following the decision of Zafeirakis Zafeirakopoulos:
# "use them as wrappers for Nemo's structures; in the future they could have their own
# implementations with fallback to Nemo".
#
# EXTENSION POINT. Every operation on an alcyon structure S (the symbols ZZ, QQ, ... and the
# wrappers Ring, Field) goes through `backend(S)`, the Nemo / AbstractAlgebra object that
# implements it. A future own implementation either
#   * defines a new subtype of AbstractRing / AbstractField and methods for the generic
#     functions below (zero, one, characteristic, (R)(x), ...): its own methods are then used
#     and nothing reaches Nemo; or
#   * overrides single methods for an existing wrapper and leaves the rest to the fallbacks,
#     which call the same function on `backend(S)`.

export backend

"""
    backend(S)

The Nemo / AbstractAlgebra structure that implements the alcyon structure `S`:
`backend(ZZ) === Nemo.ZZ`, `backend(QQ) === Nemo.QQ`, `backend(RR)` / `backend(CC)` are Nemo's
arbitrary-precision ball fields, `backend(AA)` is Nemo's `QQBarField()`, and `backend(Ring(R)) === R`. A Nemo / AbstractAlgebra ring
is its own backend, so functions that accept a coefficient ring accept both kinds.
"""
function backend end
backend(::Type{ZZ}) = Nemo.ZZ
backend(::Type{QQ}) = Nemo.QQ
backend(::Type{RR}) = Nemo.RealField()
backend(::Type{CC}) = Nemo.ComplexField()
backend(::Type{AA}) = Nemo.QQBarField()      # 2026: the algebraic numbers
backend(S::Union{Ring,Field}) = S.backend === nothing ?
    throw(ArgumentError("$(typeof(S).name.name)() has no backend ring")) : S.backend
backend(R::AbstractAlgebra.NCRing) = R
# Julia number types as coefficient rings
backend(::Type{<:Integer}) = Nemo.ZZ
backend(::Type{<:Rational}) = Nemo.QQ

# the symbols as wrappers: ZZ(3) == Nemo.ZZ(3), zero(QQ), ...
(S::Type{ZZ})(x...) = backend(S)(x...)
(S::Type{QQ})(x...) = backend(S)(x...)
(S::Type{RR})(x...) = backend(S)(x...)
(S::Type{CC})(x...) = backend(S)(x...)
(S::Type{AA})(x...) = backend(S)(x...)

# Ring(ZZ), Field(QQ): the wrappers of the Nemo rings behind the symbols
Ring(S::Union{Type{ZZ},Type{QQ},Type{RR},Type{CC},Type{AA}}) = Ring(backend(S))
Field(S::Union{Type{QQ},Type{RR},Type{CC},Type{AA}}) = Field(backend(S))
Field(::Type{ZZ}) = throw(ArgumentError("Field: ZZ is not a field"))

# generic delegation (the fallbacks of the extension point)
(R::Ring)(x...) = backend(R)(x...)
(F::Field)(x...) = backend(F)(x...)
Base.zero(S::Union{Type{ZZ},Type{QQ},Type{RR},Type{CC},Type{AA},Ring,Field}) = zero(backend(S))
Base.one(S::Union{Type{ZZ},Type{QQ},Type{RR},Type{CC},Type{AA},Ring,Field}) = one(backend(S))
Base.in(x, S::Union{Ring,Field}) = AbstractAlgebra.parent(x) == backend(S)
Base.:(==)(a::Union{Ring,Field}, b::Union{Ring,Field}) = typeof(a).name === typeof(b).name && a.backend == b.backend
Base.hash(a::Union{Ring,Field}, h::UInt) = hash(a.backend, hash(typeof(a).name.name, h))

"""    characteristic(S)  -- delegated to Nemo"""
characteristic(S::Union{Type{ZZ},Type{QQ},Type{RR},Type{CC},Type{AA},Ring,Field}) = Nemo.characteristic(backend(S))
"""    elem_type(S)  -- the Julia type of the elements (of the backend)"""
elem_type(S::Union{Type{ZZ},Type{QQ},Type{RR},Type{CC},Type{AA},Ring,Field}) = AbstractAlgebra.elem_type(backend(S))
is_field(S::Union{Type{ZZ},Type{QQ},Type{RR},Type{CC},Type{AA},Ring,Field}) = backend(S) isa AbstractAlgebra.Field
public characteristic, elem_type, is_field

function Base.show(io::IO, S::Union{Ring,Field})
    name = typeof(S).name.name
    S.backend === nothing ? print(io, name, "()") : print(io, name, "(", S.backend, ")")
end
