@testitem "Whether a binary is up–down follows the spin of the heavier body" setup = [
    VocabularySamples
] begin
    # A binary is up–down when the spin of its heavier body has a positive component along
    # the orbital axis `ℓ̂` and that of its lighter body a negative one.  This item gives
    # `isupdown` each of the nine pairs of signs, including zero, with body 1 heavier, with
    # body 2 heavier, and with equal masses, where body 1 counts as the heavier.  It then
    # gives it spins with large components across `ℓ̂`, which must not matter, whether the
    # frame is rotated or not.  The result is a truth value, so any error in it is detected.
    using PostNewtonian: isupdown, Quasispherical

    along(M₁, M₂, χ₁ˡ, χ₂ˡ) = BBH(Quasicircular(M₁, M₂, χ₁ˡ, χ₂ˡ, 0.2, 0.0))
    for first ∈ (-0.5, 0.0, 0.5), second ∈ (-0.3, 0.0, 0.3)
        @test isupdown(along(0.6, 0.4, first, second)) == (first > 0 > second)
        @test isupdown(along(0.4, 0.6, first, second)) == (second > 0 > first)
        @test isupdown(along(0.5, 0.5, first, second)) == (first > 0 > second)
    end

    # The rotor (√½, √½, 0, 0) turns `ẑ` into `-ŷ`, which is `ℓ̂` for the second pair.
    across(χ⃗₁, χ⃗₂, rotor...) =
        BBH(Quasispherical(0.6, 0.4, χ⃗₁..., χ⃗₂..., rotor..., 0.2, 0.0))
    @test isupdown(across((0.7, 0.0, 0.1), (0.0, 0.7, -0.1), 1.0, 0.0, 0.0, 0.0))
    @test !isupdown(across((0.7, 0.0, -0.1), (0.0, 0.7, 0.1), 1.0, 0.0, 0.0, 0.0))
    @test isupdown(across((0.7, -0.1, -0.1), (0.0, 0.1, 0.7), √0.5, √0.5, 0.0, 0.0))
    @test !isupdown(across((0.0, 0.1, 0.7), (0.0, -0.1, -0.7), √0.5, √0.5, 0.0, 0.0))
end
