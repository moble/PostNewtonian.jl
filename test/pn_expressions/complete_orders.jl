@testitem "Each expression stops at its complete order under TruncateIncomplete" setup = [
    VocabularySamples, NonspinningStates
] begin
    # Each of the package's expressions declares, with `complete_order`, the PN order
    # through which it is completely known for binaries of a given spin trait, and under
    # `TruncateIncomplete` its series stops there.  So for one binary of each trait, with
    # the states `Nonspinning` (`NoSpins`), `Quasicircular` (`AlignedSpins`), and
    # `Quasispherical` with spins in every direction (`GenericSpins`), the declared order
    # must be exactly the one written out here, for the three traits in that order, as
    # given in the docstring of the expression, and the expression at 6PN under
    # `TruncateIncomplete` must be exactly its value at that order.  The modes are checked
    # through `ℓ = 4`, with one mode for which the general formula names itself, `h[8, -7]`,
    # and the one mode of the supermomentum that has an order of its own, `Ψ_M[10, 0]`.  A
    # failure means that a declaration was changed, that an expression would keep a partial
    # term when the caller asked for complete terms only, or that the order of an
    # expression inside another would not follow the outer one.
    using PostNewtonian: complete_order, spin_trait, orbit_trait, TruncateIncomplete
    using PostNewtonian: ℰ, ℱ, Ω⃗ᵪ₁, Ω⃗ᵪ₂, Ω⃗ₚ, Ṁ₁, Ṁ₂, Ṡ₁, Ṡ₂, h, Ψ_M
    using PostNewtonian.PNExpressions: Γ
    using .NonspinningStates: nonspinning
    using Quaternionic: Rotor

    precessing = BBH(;
        M₁=0.6,
        M₂=0.4,
        χ⃗₁=(0.1, 0.2, 0.3),
        χ⃗₂=(-0.2, 0.1, -0.1),
        R=Rotor(1, 2, 3, 4),
        v=0.25,
        Φ=1,
    )
    declared = (
        (ℰ,) => (9//2, 7//2, 3//2),
        (ℱ,) => (9//2, 3, 3//2),
        (Γ,) => (3, 3, 3//2),
        (Ω⃗ᵪ₁, Ω⃗ᵪ₂) => (2, 1, 1),
        (Ω⃗ₚ,) => (1, 1, 1),
        (Ṁ₁, Ṁ₂) => (5//2, 5//2, 5//2),
        (Ṡ₁, Ṡ₂) => (0, 0, 0),
        (h[2, 2], h[2, -2]) => (4, 2, 2),
        (h[3, 3], h[3, 1], h[3, -1], h[3, -3]) => (7//2, 2, 2),
        (h[2, 1], h[2, -1], h[3, 2], h[3, -2]) => (3, 2, 2),
        (h[4, 4], h[4, 3], h[4, 2], h[4, 1]) => (3, 2, 2),
        (h[4, -1], h[4, -2], h[4, -3], h[4, -4], h[8, -7]) => (3, 2, 2),
        (h[2, 0], h[3, 0], h[4, 0]) => (3, 0, 0),
        Tuple(Ψ_M[ℓ, m] for ℓ ∈ 0:4 for m ∈ (-ℓ):ℓ) => (3, 2, 2),
        (Ψ_M[10, 0],) => (5//2, 2, 2),
    )
    binaries = (nonspinning(), black_holes(), precessing)
    truncated = PNApproximation(6; incomplete=TruncateIncomplete())
    for (group, orders) ∈ declared, q ∈ group, (binary, order) ∈ zip(binaries, orders)
        @test complete_order(q, spin_trait(binary), orbit_trait(binary)) == order
        @test q(binary, truncated) == q(binary, PNApproximation(order))
    end
end
