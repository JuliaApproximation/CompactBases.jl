# * Materialization of operator matrices
#
# Matrix representations of linear operators are formed as products
# such as `A'*D*B` or `A'*D'*O*D*B`, where `A` and `B` are (possibly
# restricted) bases of this package. To support such a product, a basis
# implements two methods:
#
# - `operator_matrix(T, Ac, ops..., B)`, which allocates a suitable
#   (uninitialized) matrix with element type `T`, and
#
# - `operator_matrix!(dest, Ac, ops..., B)`, which computes the matrix
#   elements in-place, possibly dispatching on the type of `dest`.
#
# The generic machinery below then hooks these into the simplification
# mechanism of LazyArrays.jl/ContinuumArrays.jl, such that the infix
# product `A'*D*B`, `apply(*, A', D, B)`, `materialize(applied(*, A',
# D, B))`, and `copyto!(dest, applied(*, A', D, B))` all work.

const CompactBra = AdjointBasisOrRestricted{<:CompactBasis}
const CompactKet = BasisOrRestricted{<:CompactBasis}

"""
    operator_matrix(T, Ac, ops..., B)

Allocate an uninitialized matrix with element type `T`, suitable for
storing the matrix representation of the operator product `ops...`
between the bra basis `Ac` and the ket basis `B`. See also
[`operator_matrix!`](@ref).
"""
function operator_matrix end

"""
    operator_matrix!(dest, Ac, ops..., B)

Compute the matrix representation of the operator product `ops...`
between the bra basis `Ac` and the ket basis `B`, storing the result
in `dest`, which has been allocated by [`operator_matrix`](@ref).
"""
function operator_matrix! end

"""
    has_operator_matrix(Ac, ops..., B)

Returns `true` if the matrix representation of the operator product
`ops...` between `Ac` and `B` is implemented, i.e. if there is an
applicable [`operator_matrix`](@ref) method.
"""
has_operator_matrix(args...) =
    hasmethod(operator_matrix, Tuple{Type{promote_type(map(eltype, args)...)}, map(typeof, args)...})

"""
    materialize_operator(Ac, ops..., B)

Compute the matrix representation of the operator product `ops...`
between the bra basis `Ac` and the ket basis `B`. The default
implementation allocates the matrix via [`operator_matrix`](@ref) and
fills it via [`operator_matrix!`](@ref), but this method may be
overloaded for operators whose representation is not a plain matrix
(e.g. implicit finite-differences).
"""
function materialize_operator(args...)
    M = ApplyQuasiArray(*, args...)
    copyto!(similar(M), M)
end

const OperatorProduct{T} = ApplyQuasiMatrix{T,typeof(*),<:Tuple{CompactBra,Vararg{Any}}}

function Base.similar(M::OperatorProduct, ::Type{T}=eltype(M)) where T
    has_operator_matrix(M.args...) ||
        return invoke(similar, Tuple{AbstractQuasiArray, Type{T}}, M, T)
    operator_matrix(T, M.args...)
end

function Base.copyto!(dest::AbstractMatrix, M::OperatorProduct)
    axes(dest) == axes(M) || throw(DimensionMismatch("axes must be same"))
    operator_matrix!(dest, M.args...)
    dest
end

# Products with three or more factors, e.g. A'*D*B, are simplified via
# LazyArrays.simplify; if we do not support a particular product, we
# defer to the default implementation, which tries to simplify
# sub-products or leaves the product lazy.
function LazyArrays.simplifiable(::typeof(*), Ac::CompactBra, op₁, op₂, args...)
    has_operator_matrix(Ac, op₁, op₂, args...) && return Val(true)
    invoke(LazyArrays.simplifiable, Tuple{typeof(*), Vararg{Any}}, *, Ac, op₁, op₂, args...)
end

function LazyArrays._simplify(::typeof(*), Ac::CompactBra, op₁, op₂, args...)
    has_operator_matrix(Ac, op₁, op₂, args...) && return materialize_operator(Ac, op₁, op₂, args...)
    invoke(LazyArrays._simplify, Tuple{typeof(*), Vararg{Any}}, *, Ac, op₁, op₂, args...)
end

# Since ContinuumArrays v0.13, two-factor products, e.g. the mass
# matrix A'*B, are not simplified via LazyArrays.simplify, but by
# dispatching on `mul` (cf. ContinuumArrays.@simplify).
function LazyArrays.simplifiable(::typeof(*), Ac::CompactBra, B::CompactKet)
    has_operator_matrix(Ac, B) && return Val(true)
    invoke(LazyArrays.simplifiable, Tuple{typeof(*), Any, Any}, *, Ac, B)
end

function ContinuumArrays.mul(Ac::CompactBra, B::CompactKet)
    has_operator_matrix(Ac, B) && return materialize_operator(Ac, B)
    invoke(ContinuumArrays.mul, Tuple{Any,Any}, Ac, B)
end

# * Lazy partial products of derivatives
#
# Since ContinuumArrays v0.13, `D*B` (and its adjoint `B'*D'`) is
# eagerly simplified to `diff(B)`, which is meant for bases whose
# derivatives can be expressed in closed form in another basis
# (e.g. Legendre → Ultraspherical). The bases in this package instead
# only support materialization of complete bilinear forms, such as
# `B'*D*B` or `B'*D'*D*B`, via [`materialize_operator`](@ref). Since
# Julia's n-ary `*` folds from the left, i.e. `B'*D'*D*B ==
# ((B'*D')*D)*B`, we need to keep the partial products lazy, such
# that all factors are collected before simplification.

LazyArrays.simplifiable(::typeof(*), ::Derivative, ::BasisOrRestricted{<:CompactBasis}) = Val(false)
LazyArrays.simplifiable(::typeof(*), ::AdjointBasisOrRestricted{<:CompactBasis}, ::QuasiAdjoint{<:Any,<:Derivative}) = Val(false)

# ContinuumArrays.@simplify generates two-argument `mul` methods
# directly, bypassing `simplifiable`, so we also have to override
# those.
ContinuumArrays.mul(D::Derivative, B::BasisOrRestricted{<:CompactBasis}) =
    ApplyQuasiArray(*, D, B)
ContinuumArrays.mul(Bc::AdjointBasisOrRestricted{<:CompactBasis}, Dc::QuasiAdjoint{<:Any,<:Derivative}) =
    ApplyQuasiArray(*, Bc, Dc)
