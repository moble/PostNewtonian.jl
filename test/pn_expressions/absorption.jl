@testitem "χ⃗̇ₐ₁ changes the spin along itself as the horizon absorbs" setup = [
    VocabularySamples
] begin
    # `χ⃗̇ₐ₁` is the rate at which absorption at the horizon of black hole 1 changes its
    # spin, `χ⃗₁ = c S⃗₁ / (G M₁²)`.  The hole absorbs angular momentum along its own spin at
    # the rate `Ṡ₁`, and its mass grows at the rate `Ṁ₁`, so the derivative of the quotient
    # is `Ṡ₁/M₁²` along the spin less `2 Ṁ₁ χ⃗₁/M₁`, with `G = c = 1`.  This item checks the
    # component of the rate along `χ⃗₁`, and that the component across it vanishes, for a
    # hole with a spin in a general direction.  For a hole without spin, which has no
    # direction of its own, the rate must be `Ṡ₁/M₁²` along `ℓ̂`.  `χ⃗̇ₐ₂` must be `χ⃗̇ₐ₁`
    # of the binary with its bodies exchanged.  The binaries precess, with a rotated frame,
    # in four number types, at 2.5PN, with every known term, and at 0PN, where `Ṁ₁` is zero,
    # as is the `Ṡ₁` of a hole without spin.  Both sides combine a few numbers, so they
    # agree to `ϵ = 8eps(T)`.  A wrong direction, a wrong sign, or a missing factor of 2 is
    # an error of order one.
    using PostNewtonian: χ⃗̇ₐ₁, χ⃗̇ₐ₂, Ṁ₁, Ṡ₁, M₁, χ⃗₁, ℓ̂, swapped
    using LinearAlgebra: ⋅, ×
    using Quaternionic: Rotor

    precessing(T; χ⃗₁=(1//10, 2//10, 3//10)) = BBH(;
        M₁=T(6//10),
        M₂=T(4//10),
        χ⃗₁=T.(χ⃗₁),
        χ⃗₂=T.((-2//10, 1//10, 4//10)),
        R=Rotor(T.((1, 2, 3, 4))...),
        v=T(1//4),
    )
    newtonian = PNApproximation(0)
    for T ∈ number_types, a ∈ (newtonian, PNApproximation(5//2), PNApproximation())
        ϵ = 8eps(T)
        b = precessing(T)
        χ, χ̇ = χ⃗₁(b), χ⃗̇ₐ₁(b, a)
        absorbed = Ṡ₁(b, a) / M₁(b)^2
        @test χ ⋅ χ̇ ≈ abs(χ) * absorbed - 2Ṁ₁(b, a) / M₁(b) * abs(χ)^2 rtol = ϵ
        @test abs(χ × χ̇) ≤ ϵ * abs(χ) * abs(absorbed)
        @test (Ṁ₁(b, a) == 0) == (a === newtonian)

        without_spin = precessing(T; χ⃗₁=(0, 0, 0))
        absorbed = Ṡ₁(without_spin, a) / M₁(without_spin)^2
        @test (absorbed == 0) == (a === newtonian)
        @test χ⃗̇ₐ₁(without_spin, a) ≈ absorbed * ℓ̂(without_spin) rtol = ϵ

        for binary ∈ (b, without_spin)
            @test χ⃗̇ₐ₂(swapped(binary), a) ≈ χ⃗̇ₐ₁(binary, a) rtol = ϵ
            @test χ⃗̇ₐ₂(binary, a) ≈ χ⃗̇ₐ₁(swapped(binary), a) rtol = ϵ
        end
    end
end
