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
