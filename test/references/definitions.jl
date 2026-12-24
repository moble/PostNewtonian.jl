@testitem "The effective spins of Buonanno et al. (2012) equal Eq. (3.4) by hand" setup = [
    ReferenceSamples
] begin
    # `check_reference` doesn't detect a wrong exponent or sign, and for black holes the
    # exponents of Eq. (3.4) of Buonanno et al. (2012) don't matter, because the constants
    # `κ₁` and `κ₂` of the bodies' quadrupoles are 1.  This item evaluates the effective
    # spins `S⃗₀⁺` and `S⃗₀⁻` on the sample `small_κ`, where `κ₁ = 1/2` and `κ₂ = 3/2`, so
    # that the inner root `√(1 - κ₁ κ₂)` is 1/2, and compares them with the printed equation
    # evaluated by hand.  The masses are 0.6 and 0.4, and the spins are 0.1 and -0.05 along
    # `ℓ̂`, so the components of `S⃗₁` and `S⃗₂` along `ℓ̂` are `0.6² × 0.1` and
    # `0.4² × (-0.05)`.  The two terms of `S⃗₀⁺` are 0.056 and -0.019, and those of `S⃗₀⁻`
    # are ±0.032, which cancel.  Every component agrees to within `ϵ = 8eps()`, while an
    # error in a sign or an exponent of the equation changes a component by more than 0.005.
    # A failure means that the modes of a precessing binary would have wrong spin–spin terms
    # wherever `κ₁` and `κ₂` differ from 1.
    using PostNewtonian: n̂, λ̂, ℓ̂
    using PostNewtonian.BuonannoEtAl2012: S⃗₀⁺, S⃗₀⁻
    using .ReferenceSamples: small_κ, harmonic
    using LinearAlgebra: ⋅

    ϵ = 8eps()
    S₁, S₂ = 0.6^2 * 0.1, 0.4^2 * (-0.05)
    plus = 1 / 0.6 * (1 / 3)^(1 / 4) * √(3 / 2) * S₁ + 1 / 0.4 * 3^(1 / 4) * √(1 / 2) * S₂
    minus = 1 / 0.4 * 3^(1 / 4) * √(3 / 2) * S₂ + 1 / 0.6 * (1 / 3)^(1 / 4) * √(1 / 2) * S₁
    for (effective_spin, expected) ∈ ((S⃗₀⁺, plus), (S⃗₀⁻, minus))
        vector = effective_spin(small_κ, harmonic)
        @test vector ⋅ ℓ̂(small_κ) ≈ expected atol = ϵ
        @test vector ⋅ n̂(small_κ) ≈ 0 atol = ϵ
        @test vector ⋅ λ̂(small_κ) ≈ 0 atol = ϵ
    end
end

@testitem "`sin²θ` of Alvi (2001) is accurate for a spin close to `n̂`" setup = [
    ReferenceSamples
] begin
    # Alvi (2001) gives the rates at which a black hole absorbs angular momentum and energy
    # from its orbit, `Ṡ₁` and `Ṁ₁`, in terms of the angle `θ` between its spin and the line
    # between the holes.  The module computes `sin²θ` from a cross product, because
    # `1 - cos²θ` is zero in `Float64` when the spin lies within about 1e-8 radians of the
    # line, and the rates would then be `NaN`.  This item checks that the two forms agree
    # to within `ϵ = 8eps()` on the sample `precessing`, where neither loses digits.  Then
    # it puts the spin 1e-9 radians from the direction `n̂` of the line, and checks, to
    # within `ϵ`, that `sin²θ` is `sin(1e-9)²`, and that both rates equal their values in
    # `BigFloat`.  A failure means that an evolution could end where a spin in the orbital
    # plane passes close to the line.
    using PostNewtonian: Alvi2001, n̂
    using .ReferenceSamples: precessing, harmonic
    using LinearAlgebra: ⋅

    ϵ = 8eps()
    cosθ = Alvi2001.Ŝ₁(precessing, harmonic) ⋅ n̂(precessing)
    @test Alvi2001.sin²θ(precessing, harmonic) ≈ 1 - cosθ^2 rtol = ϵ

    θ = 1e-9
    close = BBH(; M₁=0.5, M₂=0.5, χ⃗₁=(0.8cos(θ), 0, 0.8sin(θ)), v=0.25)
    @test Alvi2001.sin²θ(close, harmonic) ≈ sin(θ)^2 rtol = ϵ
    for rate ∈ (Alvi2001.Ṡ₁, Alvi2001.Ṁ₁)
        @test rate(close, harmonic) ≈ rate(map(big, close), harmonic) rtol = ϵ
    end
end
