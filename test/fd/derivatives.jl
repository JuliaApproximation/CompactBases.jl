@testset "Derivatives" begin
    @testset "Normal finite-differences" begin
        B = FiniteDifferences(5,1.0)
        D = Derivative(axes(B,1))

        ∇ = applied(*, B', D, B)
        ∇² = applied(*, B', D', D, B)

        ∂ = materialize(∇)
        T = materialize(∇²)

        @test ∂ isa Tridiagonal
        @test T isa SymTridiagonal

        @test all(diag(∂) .== 0)
        @test all(diag(∂,1) .== 0.5)
        @test all(diag(∂,-1) .== -0.5)

        @test all(diag(T) .== -2)
        @test all(diag(T,1) .== 1)
        @test all(diag(T,-1) .== 1)
    end

    @testset "Restricted bases" begin
        N = 10
        ρ = 1.0

        R = StaggeredFiniteDifferences(N, ρ)
        r = axes(R, 1)
        D = Derivative(r)

        ∇ = R'D*R
        ∇² = R'D'D*R

        for (sela,selb) in Iterators.product([1:10, 3:6, 8:10, 5:10, 4:5], [1:10, 3:6, 8:10, 5:10, 4:5])
            # In case we have partially overlapping restrictions, the
            # bandwidth will not be the full three-point stencil, and if we
            # have no overlap at all, the bandwidth will be zero.
            overlap = sela ∩ selb
            expected_bandwidth = isempty(overlap) ? 0 : min(3, length(overlap)+1)

            Ra = R[:,sela]
            Rb = R[:,selb]

            ∂ = Ra'D*Rb
            @test ∂ == Matrix(∇)[sela,selb]
            if sela == selb
                @test bandwidths(∂) == (1,1)
            end
            @test ∂ isa BandedMatrix
            @test length(bandrange(∂)) == expected_bandwidth

            ∂² = Ra'D'*D*Rb
            @test ∂² == Matrix(∇²)[sela,selb]
            if sela == selb
                @test bandwidths(∂) == (1,1)
            end
            @test ∂² isa BandedMatrix
            @test length(bandrange(∂²)) == expected_bandwidth
        end
    end

    @testset "Implicit finite differences" begin
        N = 10
        ρ = 0.3
        Z = 1.0
        R = ImplicitFiniteDifferences(N, ρ)
        r = axes(R, 1)
        @testset "Singular origin=$(singular_origin)" for singular_origin = [true, false]
            D̃ = Derivative(r)
            D = singular_origin ? CoulombDerivative(D̃, Z, 0) : D̃

            λ,δβ₁ = if singular_origin
                √3 - 2, -Z*ρ*inv(12 - 10*Z*ρ)
            else
                0,0
            end

            ∂ = R'D*R
            @test ∂ isa CompactBases.ImplicitDerivative

            @test ∂.Δ isa Tridiagonal
            @test ∂.Δ[1,1] ≈ λ/2ρ
            @test all(iszero, ∂.Δ.d[2:end])
            @test all(∂.Δ.dl .≈ -1/2ρ)
            @test all(∂.Δ.du .≈ 1/2ρ)

            @test ∂.M isa SymTridiagonal
            @test ∂.M[1,1] ≈ (4+λ)/6
            @test all(∂.M.dv[2:end] .≈ 4/6)
            @test all(∂.M.ev .≈ 1/6)


            ∂² = R'D'D*R
            @test ∂ isa CompactBases.ImplicitDerivative

            @test ∂².Δ isa SymTridiagonal
            @test ∂².Δ[1,1] ≈ -2*(1+δβ₁)/ρ^2
            @test all(∂².Δ.dv[2:end] .≈ -2/ρ^2)
            @test all(∂².Δ.ev .≈ 1/ρ^2)

            @test ∂².M isa SymTridiagonal
            @test ∂².M[1,1] ≈ (-1/2)*(-(10-2δβ₁)/6)
            @test all(∂².M.dv[2:end] .≈ (-1/2)*(-10/6))
            @test all(∂².M.ev .≈ (-1/2)*(-1/6))
        end

        @testset "Action of ImplicitDerivative" begin
            r = axes(R, 1)
            D = Derivative(r)
            n = size(R, 2)
            x = randn(n)
            y₀ = randn(n)
            for ∂ in (R'D*R, R'D'D*R, 3*(R'D'D*R))
                ref = ∂.c*(∂.M \ (∂.Δ*x))
                @test ∂*x ≈ ref
                @test mul!(similar(x), ∂, x) ≈ ref
                @test mul!(fill(NaN, n), ∂, x) ≈ ref
                @test mul!(similar(x), ∂, x, 2.0, 0.0) ≈ 2ref
                # The previous contents of y should only be scaled by
                # β, and not be acted on by M⁻¹.
                @test mul!(copy(y₀), ∂, x, 1.0, 1.0) ≈ ref + y₀
                @test mul!(copy(y₀), ∂, x, 2.0, -0.5) ≈ 2ref - 0.5y₀
                # Accumulating the actions of several operators
                y = zeros(n)
                mul!(y, Diagonal(y₀), x, 1.0, 1.0)
                mul!(y, ∂, x, 1.0, 1.0)
                @test y ≈ y₀ .* x + ref
                @test copyto!(similar(x), LazyArrays.ArrayLayouts.Mul(∂, x)) ≈ ref
            end
        end

        @testset "Restricted bases" begin
            R̃ = R[:, 1:5]
            D = Derivative(axes(R̃, 1))

            @test_throws DimensionMismatch R̃'D*R
            @test_throws DimensionMismatch R'D*R̃
            @test_throws DimensionMismatch R̃'D'D*R
            @test_throws DimensionMismatch R'D'D*R̃

            ∂ = R̃'D*R̃
            @test ∂ isa CompactBases.ImplicitDerivative
            @test size(∂) == (5,5)

            ∂² = R̃'D'D*R̃
            @test ∂² isa CompactBases.ImplicitDerivative
            @test size(∂²) == (5,5)

            @warn "Need to test correctness of ImplicitDerivative in restricted bases"
        end
    end
end

@testset "Derivative accuracy" begin
    Ns = 2 .^ (5:20)

    d = 1.0
    f,g,h,a,b = derivative_test_functions(d)

    @testset "kind = $B" for (order,B) in [(2,FiniteDifferences),
                                           (4,ImplicitFiniteDifferences)]
        @info "$B derivative accuracy"
        hs,ϵg,ϵh,ϵh′,pg,ph,ph′ = compute_derivative_errors(Ns, f, g, h, 1) do N
            B(range(a, stop=b, length=N+2)[2:end-1])
        end

        @test isapprox(pg, order, atol=0.03) || pg > order
        @test isapprox(ph, order, atol=0.03) || ph > order
    end
    @testset "kind = StaggeredFiniteDifferences" begin
        dd = b-a
        @testset "$(label)" for (order,label,fun) = [(2.0, "Uniform", N -> (N,dd/(N+1))),
                                                     (2.0, "Non-uniform", N -> (dd*(1 .- cos.(π*range(0,stop=1,length=N+2)[2:end-1]))/2,))]
            @info "$(label) StaggeredFiniteDifferences derivative accuracy"
            hs,ϵg,ϵh,ϵh′,pg,ph,ph′ = compute_derivative_errors(Ns, x -> f(x-dd/2), x -> g(x-dd/2), x -> h(x-dd/2), 1) do N
                StaggeredFiniteDifferences(fun(N)...)
            end

            @test isapprox(pg, order, atol=0.03) || pg > order
            @test isapprox(ph, order, atol=0.03) || ph > order
        end
    end
end

@testset "Particle-in-a-box" begin
    @testset "Eigenvalues convergence rate" begin
        Ns = 2 .^ (7:14)
        nev = 3
        L = 1.0
        @testset "kind = $B" for (order,B) in [(2,FiniteDifferences),
                                               (4,ImplicitFiniteDifferences)]
            @info "$B particle-in-a-box eigenvalues convergence rate"
            ϵλ,slopes,elapsed =
                compute_diagonalization_errors(N -> B(N, L/(N+1)), test_particle_in_a_box,
                                               Ns, L, nev,
                                               verbosity=1)
            for (p,o) in zip(slopes, [order,order-1,order-1])
                @test isapprox(p, o, atol=0.1) || p > o
            end
        end
    end
end

# This tests the discretization of the Laplacian, especially near
# the origin where the potential term is singular.
@testset "Hydrogen bound states" begin
    @testset "Eigenvalues and eigenvectors" begin
        rₘₐₓ = 300
        ρ = 0.25
        N = ceil(Int, rₘₐₓ/ρ + 1/2)

        R = StaggeredFiniteDifferences(N, ρ)
        r = axes(R, 1)

        D = CoulombDerivative(Derivative(Base.axes(R,1)), 1, 0)
        Tm = (R'D'D*R) / -2
        @test Tm isa SymTridiagonal

        V = R'*QuasiDiagonal((r -> -inv(r)).(r))*R

        H = Tm + V

        ee = eigen(H)

        n = 1:10
        λₐ = -inv.(2n.^2)

        abs_error = ee.values[n] - λₐ
        rel_error = abs_error ./ abs.(1e-10 .+ abs.(λₐ))

        @test abs_error[1] < 3e-5
        @test all(rel_error .< 1e-3)

        r̃ = locs(R)
        # Table 2.2 Foot (2005)
        Rₐ₀ = [2exp.(-r̃),
               -(1/2)^1.5 * 2 * (1 .- r̃/2).*exp.(-r̃/2), # Why the minus?
               (1/3)^1.5 * 2 * (1 .- 2r̃/3 .+ 2/3*(r̃/3).^2).*exp.(-r̃/3)]
        expected_errors = [1e-3,1e-3,2e-3]

        for i = 1:3
            v = ee.vectors[:,i]
            N = norm(v)*√ρ
            # The sign from the diagonalization is arbitrary; make max lobe positive
            N *= sign(v[argmax(abs.(v))])
            abs_error = v/N .- r̃.*Rₐ₀[i]
            @test norm(abs_error)/abs(1e-10+norm(r̃.*Rₐ₀[i])) < expected_errors[i]
        end
    end

    @testset "Eigenvalues convergence rate" begin
        Ns = 2 .^ (7:14)
        nev = 3
        rₘₐₓ = 100.0
        Z = 1.0
        ℓ = 0

        @testset "kind = $B" for (order,B) in [(2,StaggeredFiniteDifferences),
                                               (4,ImplicitFiniteDifferences)]
            @info "$B hydrogen eigenvalues convergence rate"
            ϵλ,slopes,elapsed = compute_diagonalization_errors(test_singular_scheme, Ns, Z, ℓ, nev, verbosity=1) do N
                ρ = B == StaggeredFiniteDifferences ? rₘₐₓ/(N+0.5) : rₘₐₓ/(N+1)
                B(N, ρ)
            end
            for p in slopes
                @test isapprox(p, order, atol=0.04) || p > order
            end
        end
    end
end

@testset "Boundary corrections" begin
    @testset "Staggered R'D'ODR, Tridiagonal == SymTridiagonal" begin
        R = StaggeredFiniteDifferences(0.01, 0.5, 0.1, 3.0)
        x = axes(R,1)
        D = Derivative(x)
        n = size(R,2)
        for g in (r -> 1 + r^2, r -> exp(-r), r -> 1.0)
            O = QuasiDiagonal(g.(x))
            ref = R'*D'*O*D*R
            @test ref isa SymTridiagonal
            # Explicitly materialize into a Tridiagonal (ApplyQuasiArray,
            # not applied(...), to reach operator_matrix!).
            dest = Tridiagonal(zeros(n-1), zeros(n), zeros(n-1))
            copyto!(dest, ApplyQuasiArray(*, R', D', O, D, R))
            @test dest == ref
        end
    end

    @testset "Implicit FD, non-uniform, ℓ = 1: first row exact for r², r³" begin
        # Near the origin, ℓ = 1 solutions behave as r², and the
        # first row of M ψ'' = Δ ψ (with ψ(0) = 0) should be exact
        # for r² and r³, cf. Eq. (35) of Patchkovskii (2016).
        for (ρmin, ρmax) in [(0.2, 0.5), (0.05, 0.5), (0.01, 0.3)]
            R = ImplicitFiniteDifferences(ρmin, ρmax, 0.1, 10.0)
            CD = CoulombDerivative(Derivative(axes(R,1)), 1.0, 1)
            ∂² = R'*CD'*CD*R
            r₁,r₂ = R.r[1],R.r[2]
            for (ψ,ψ″) in [(r -> r^2, r -> 2one(r)), (r -> r^3, r -> 6r)]
                @test ∂².M[1,1]*ψ″(r₁) + ∂².M[1,2]*ψ″(r₂) ≈ ∂².Δ[1,1]*ψ(r₁) + ∂².Δ[1,2]*ψ(r₂)
            end
        end
    end

    @testset "Implicit FD, non-uniform, ℓ = 1: hydrogen eigenvalues" begin
        # On a coarse grid, the error is dominated by the boundary,
        # and the correction should improve the eigenvalues
        # significantly.
        R = ImplicitFiniteDifferences(0.2, 0.5, 0.1, 80.0)
        r = axes(R,1)
        ℓ, nev = 1, 3
        λₐ = -inv.(2((1:nev) .+ ℓ).^2)
        errors = map((CoulombDerivative(Derivative(r), 1, ℓ), Derivative(r))) do D
            Tm = apply(*, R', D', D, R) / -2 + R'*QuasiDiagonal((r -> ℓ*(ℓ+1)/2r^2).(r))*R
            H = Tm + R'*QuasiDiagonal((r -> -inv(r)).(r))*R
            λ,_ = diagonalize_hamiltonian(H, R, nev, 1.1λₐ[1])
            maximum(abs, real.(λ) - λₐ)
        end
        corrected, uncorrected = errors
        @test corrected < 1e-6
        @test corrected < uncorrected/10
    end
end
