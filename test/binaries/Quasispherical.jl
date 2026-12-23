@testitem "`Quasispherical` agrees with `Quasicircular` on aligned spins" begin
    # A `Quasispherical` state whose spins lie along `ẑ` and whose rotor is
    # `R = exp(Φ 𝐤 / 2)` describes the same binary as the `Quasicircular` state with those
    # numbers, so every quantity must have the same value on both.  This item compares
    # every quantity of the vocabulary, and the binding energy `ℰ`, the flux `ℱ`, and the
    # mode `h[2, 2]` under the default approximation, on binaries of two black holes with
    # several masses, spins, and phases, in `Float64` and `BigFloat`.  The values agree to
    # within `ϵ = 8eps(T)`, so a relative error of about `2e-15` in a formula of either
    # state, such as a rotor that turns the wrong way, is detected.  A quantity that is
    # zero on aligned spins, such as the component `χ₁ˣ` or the precession spin `χₚ`, is
    # exactly zero on one state and of order `eps(T)` on the other, where `ℓ̂` is computed
    # from the rotor, so it is compared with the absolute tolerance `ϵ`, the size of the
    # masses and spins being 1; the tests of the vocabulary check such quantities where
    # they are not zero.  The quantities that neither state can give, because a formula
    # is not written yet, are listed, so the item fails when one gains a formula.
    using PostNewtonian: PostNewtonian, PNVariables, Quantity, Quasispherical
    using PostNewtonian: MissingVariable, ℰ, ℱ, h, γₚₙ, r, r₀′, L⃗_N, χₚ
    using PostNewtonian.PNVariables: Sⁿ, Σⁿ, χ₁ˣ, χ₁ʸ, χ₂ˣ, χ₂ʸ, Rˣ, Rʸ
    using Quaternionic: 𝐤

    vocabulary = [
        getglobal(PNVariables, name) for name ∈ names(PNVariables; all=true) if
        isdefined(PNVariables, name) && getglobal(PNVariables, name) isa Quantity
    ]
    quantities = unique([vocabulary; [ℰ, ℱ, h[2, 2]]])
    vanishing = (Sⁿ, Σⁿ, χₚ, χ₁ˣ, χ₁ʸ, χ₂ˣ, χ₂ʸ, Rˣ, Rʸ)
    approximation = PNApproximation()

    cases = (
        (6//10, 4//10, 3//10, -1//5, 1),
        (1//2, 1//2, 0, 0, 5//2),
        (1//4, 3//4, 9//10, 1//2, -2),
    )
    for T ∈ (Float64, BigFloat), (m₁, m₂, a₁, a₂, phase) ∈ cases
        ϵ = 8eps(T)
        M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ = T.((m₁, m₂, a₁, a₂, 1//4, phase))
        circular = BBH(Quasicircular(; M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ))
        spherical = BBH(
            Quasispherical(; M₁, M₂, χ⃗₁=(0, 0, χ₁ˡ), χ⃗₂=(0, 0, χ₂ˡ), R=exp(Φ / 2 * 𝐤), v, Φ)
        )
        skipped = Any[]
        for q ∈ quantities
            expected = try
                q(circular, approximation)
            catch e
                e isa MissingVariable || rethrow()
                push!(skipped, q)
                @test_throws MissingVariable q(spherical, approximation)
                continue
            end
            if q ∈ vanishing
                @test q(spherical, approximation) ≈ expected atol = ϵ
            else
                @test q(spherical, approximation) ≈ expected rtol = ϵ
            end
        end
        @test Set(skipped) == Set([γₚₙ, r, r₀′, L⃗_N])
    end
end

@testitem "The states are made from keywords in either spelling" begin
    # The keyword constructors of `Quasicircular` and `Quasispherical` accept each keyword
    # in either spelling, give the defaults when a keyword is left out, and convert every
    # number to one floating-point type.  This item checks, exactly, that the ASCII and the
    # Unicode spellings give the same state, that the defaults are zero spins, the
    # identity rotor, and `Φ = 0`, that integers and rationals give `Float64`, that
    # `Float32` numbers with the default rotor give `Float32`, that a `BigFloat` anywhere
    # gives `BigFloat`, that a spin may be a tuple, a vector, or a `QuatVec`, that one,
    # two, or four numbers for a spin raise an `ArgumentError`, as do a tuple for the rotor
    # and a rotor of zero or of numbers that are not finite, and that the result is
    # inferred.  A failure means that a caller would get a different state, or a different
    # number type, from the same numbers, or a state that stores `NaN`.
    using PostNewtonian: Quasispherical
    using Quaternionic: QuatVec, Rotor, 𝐤
    using Test: @inferred

    circular = Quasicircular(0.6, 0.4, 0.3, -0.2, 0.25, 1.0)
    @test Quasicircular(; M₁=0.6, M₂=0.4, χ₁ˡ=0.3, χ₂ˡ=-0.2, v=0.25, Φ=1.0) === circular
    @test Quasicircular(; M1=0.6, M2=0.4, chi1_ell=0.3, chi2_ell=-0.2, v=0.25, Phi=1) ===
        circular
    @test Quasicircular(; M₁=3//5, M₂=2//5, v=1//4) ===
        Quasicircular(0.6, 0.4, 0.0, 0.0, 0.25, 0.0)
    @test Quasicircular(; M₁=1, M₂=1, v=big(1) / 4) isa Quasicircular{BigFloat}
    @test Quasicircular(; M₁=0.6f0, M₂=0.4f0, χ₁ˡ=0.3f0, v=0.25f0) isa
        Quasicircular{Float32}
    @test (@inferred Quasicircular(; M1=1, M2=2, v=0.25)) isa Quasicircular{Float64}

    spherical = Quasispherical(
        0.6, 0.4, 0.1, 0.2, 0.3, -0.2, 0.0, 0.1, 1.0, 0.0, 0.0, 0.0, 0.25, 1.0
    )
    for (χ⃗₁, χ⃗₂) ∈ (
        ((0.1, 0.2, 0.3), (-0.2, 0.0, 0.1)),
        ([0.1, 0.2, 0.3], [-0.2, 0.0, 0.1]),
        (QuatVec(0.1, 0.2, 0.3), QuatVec(-0.2, 0.0, 0.1)),
    )
        @test Quasispherical(; M₁=0.6, M₂=0.4, χ⃗₁, χ⃗₂, v=0.25, Φ=1) === spherical
        @test Quasispherical(; M1=0.6, M2=0.4, chi1=χ⃗₁, chi2=χ⃗₂, v=0.25, Phi=1) ===
            spherical
    end
    @test Quasispherical(; M₁=3//5, M₂=2//5, v=1//4) === Quasispherical(
        0.6, 0.4, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.25, 0.0
    )
    @test Quasispherical(; M₁=0.6f0, M₂=0.4f0, χ⃗₁=(0.1f0, 0.2f0, 0.3f0), v=0.25f0) isa
        Quasispherical{Float32}
    for wrong ∈ (0.3, (0.1, 0.2), (0.5, 0.1, 0.2, 0.3))
        @test_throws ArgumentError Quasispherical(; M₁=0.6, M₂=0.4, χ⃗₁=wrong, v=0.25)
        @test_throws ArgumentError Quasispherical(; M₁=0.6, M₂=0.4, χ⃗₂=wrong, v=0.25)
    end
    turned = Quasispherical(; M₁=1, M₂=1, R=Rotor(0, 0, 0, 1), v=1//4)
    @test (turned.Rʷ, turned.Rˣ, turned.Rʸ, turned.Rᶻ) === (0.0, 0.0, 0.0, 1.0)
    @test Quasispherical(; M₁=1, M₂=1, R=exp(big(1) * 𝐤), v=1//4) isa
        Quasispherical{BigFloat}
    @test_throws "Got `(1, 1, 0, 0)`" Quasispherical(; M₁=1, M₂=1, R=(1, 1, 0, 0), v=1//4)
    for wrong ∈ ((1, 1, 0, 0), 0, [0, 0, 0, 0], NaN, Inf)
        @test_throws ArgumentError Quasispherical(; M₁=1, M₂=1, R=wrong, v=1//4)
    end
    @test (@inferred Quasispherical(; M1=1, M2=2, chi1=QuatVec(0.1, 0.2, 0.3), v=0.25)) isa
        Quasispherical{Float64}
end
