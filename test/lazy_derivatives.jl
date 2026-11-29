# Since ContinuumArrays v0.13, `D*B` and `B'*D'` are eagerly simplified
# to `diff(B)`, which the bases in this package do not implement; we
# need to keep these partial products lazy, such that the complete
# bilinear forms can be materialized.
@testset "Lazy partial derivative products" begin
    bases = [
        FiniteDifferences(20, 0.1),
        StaggeredFiniteDifferences(20, 0.1),
        StaggeredFiniteDifferences(0.01, 0.5, 0.1, 2.0),
        ImplicitFiniteDifferences(20, 0.1),
        FEDVR(range(0, stop=2.0, length=6), 5),
        FEDVR(range(0, stop=2.0, length=6), 5, t₀=1.0, ϕ=π/5),
        BSpline(LinearKnotSet(5, 0, 2.0, 6)),
    ]
    @testset "$(nameof(typeof(B)))$(R === B ? "" : ", restricted")" for B in bases, R in (B, B[:,2:end-1])
        @test B isa CompactBasis
        @test unrestricted_basis(R) isa CompactBasis
        D = Derivative(axes(R,1))

        @test D*R isa QuasiArrays.ApplyQuasiMatrix
        @test R'*D' isa QuasiArrays.ApplyQuasiMatrix
        @test R'D isa QuasiArrays.ApplyQuasiMatrix
        @test R'D'D isa QuasiArrays.ApplyQuasiMatrix

        D1 = R'*D*R
        D2 = R'*D'*D*R
        @test !(D1 isa AbstractQuasiArray)
        @test !(D2 isa AbstractQuasiArray)
        @test size(D1) == size(D2) == (size(R,2), size(R,2))

        # The result must not depend on how the product is
        # associated. We compare the action on a vector, since
        # e.g. ImplicitDerivative does not support getindex.
        v = sin.(1:size(R,2))
        @test (R'D)*R*v == D1*v
        @test (R'D'D)*R*v == D2*v
        @test (R'*D')*(D*R)*v == D2*v
        @test materialize(applied(*, R', D', D, R))*v == D2*v
    end
end
