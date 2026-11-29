# * Derivatives

function diffop!(dest::AbstractMatrix,
                 L::BSplineOrRestricted, R::BSplineOrRestricted,
                 a, b, op=I)
    assert_compatible_bases(L,R)

    k = max(order(L),order(R))
    (bandwidth(dest,1) ≤ k-1) && (bandwidth(dest,2) ≤ k-1) ||
        throw(DimensionMismatch("Insufficient bandwidths of destination matrix"))

    # ∂' = -∂ ⇒ for weak Laplacians (in case of Dirichlet0 boundary
    # conditions), we negate the left basis.
    χ = (iseven(a) ? 1 : -1)*basis_functions(L, a)
    ξ = basis_functions(R, b)

    overlap_matrix!(dest, χ, op*ξ, weights(parent(R)))

    dest
end

diffop!(dest::BandedMatrix, B::BSplineOrRestricted, o) =
    diffop!(dest, B, B, o)

function operator_matrix(::Type{T},
                         Ac::AdjointBasisOrRestricted{<:BSpline},
                         D::Derivative,
                         B::BasisOrRestricted{<:BSpline}) where T
    Matrix(undef, parent(Ac), B, T)
end

function operator_matrix!(dest::AbstractMatrix,
                          Ac::AdjointBasisOrRestricted{<:BSpline},
                          D::Derivative,
                          B::BasisOrRestricted{<:BSpline})
    diffop!(dest, parent(Ac), B, 0, 1)
    dest
end

function operator_matrix(::Type{T},
                         Ac::AdjointBasisOrRestricted{<:BSpline},
                         Dc::QuasiAdjoint{<:Any, <:Derivative},
                         D::Derivative,
                         B::BasisOrRestricted{<:BSpline}) where T
    Matrix(undef, parent(Ac), B, T)
end

function operator_matrix!(dest::AbstractMatrix,
                          Ac::AdjointBasisOrRestricted{<:BSpline},
                          Dc::QuasiAdjoint{<:Any, <:Derivative},
                          D::Derivative,
                          B::BasisOrRestricted{<:BSpline})
    diffop!(dest, parent(Ac), B, 1, 1)
    dest
end

function operator_matrix(::Type{T},
                         Ac::AdjointBasisOrRestricted{<:BSpline},
                         Dc::QuasiAdjoint{<:Any, <:Derivative},
                         O::QuasiDiagonal,
                         D::Derivative,
                         B::BasisOrRestricted{<:BSpline}) where T
    Matrix(undef, parent(Ac), B, T)
end

function operator_matrix!(dest::AbstractMatrix,
                          Ac::AdjointBasisOrRestricted{<:BSpline},
                          Dc::QuasiAdjoint{<:Any, <:Derivative},
                          O::QuasiDiagonal,
                          D::Derivative,
                          B::BasisOrRestricted{<:BSpline})
    # Evaluate the quasi-diagonal operator O on the quadrature roots
    # of B.
    op = Diagonal(getindex.(Ref(O.diag), locs(parent(B))))
    diffop!(dest, parent(Ac), B, 1, 1, op)
    dest
end

function operator_matrix(::Type{T},
                         Ac::AdjointBasisOrRestricted{<:BSpline},
                         Dc::QuasiAdjoint{<:Any, <:Derivative},
                         O::QuasiDiagonal,
                         P::QuasiDiagonal,
                         D::Derivative,
                         B::BasisOrRestricted{<:BSpline}) where T
    Matrix(undef, parent(Ac), B, T)
end

function operator_matrix!(dest::AbstractMatrix,
                          Ac::AdjointBasisOrRestricted{<:BSpline},
                          Dc::QuasiAdjoint{<:Any, <:Derivative},
                          O::QuasiDiagonal,
                          P::QuasiDiagonal,
                          D::Derivative,
                          B::BasisOrRestricted{<:BSpline})
    # Evaluate the quasi-diagonal operators O & P on the
    # quadrature roots of B.
    op = Diagonal(getindex.(Ref(O.diag), locs(parent(B))) .*
                  getindex.(Ref(P.diag), locs(parent(B))))
    diffop!(dest, parent(Ac), B, 1, 1, op)
    dest
end
