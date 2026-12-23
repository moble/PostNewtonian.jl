@testitem "`swapped` changes every quantity as listed in its table" setup = [
    PackageQuantities, RelationSamples
] begin
    # The labels of the bodies are arbitrary, so exchanging them changes each quantity in
    # one of a few ways, which the table below gives for every quantity of the package: a
    # quantity of one body becomes its partner of the other, as `M₁` becomes `M₂`; an even
    # quantity, such as `ν` or `ℱ`, is unchanged; an odd one, such as `δ` or `n̂`, changes
    # sign; a mode `h[ℓ, m]` or `Ψ_M[ℓ, m]`, in the frame of the binary, gains the factor
    # `(-1)^m`; and the frame turns by π about `ℓ̂`, so that `Φ` becomes `Φ + π` and `R`
    # becomes `R 𝐤`, whose components are `(-Rᶻ, Rʸ, -Rˣ, Rʷ)`.  A quantity without an entry
    # fails.  This item checks the table on a quasicircular and a quasispherical binary of
    # two black holes and on a quasispherical binary of a black hole and a neutron star,
    # whose `Λ₁` must be the `Λ₂` of the original, in `Float64` and `BigFloat`.  A value
    # that the binary stores is compared exactly, and a computed one to within
    # `ϵ = 8eps(T)`, so a formula that orders the bodies, such as one written with
    # `√(1 - 4ν)` in place of the signed `δ`, fails by a relative error of order one.
    # Swapping twice gives the same binary physically, with `Φ + 2π` and `-R`, so the
    # quantities, and not the states, are compared after a second swap.  A quantity whose
    # page holds only for black holes, such as the precession `Ω⃗ᵪ₁`, raises
    # `IncompatibleBinary` for the binary with a neutron star, and the frequency `Ω_ISCO`
    # raises it for every binary with spins, and those are listed.
    using PostNewtonian: PostNewtonian, swapped, isstored, NeutronStar, BHNS
    using PostNewtonian: IncompatibleBinary, isbinaryblackhole
    using PostNewtonian: G, c, M₁, M₂, M, μ, ν, δ, ℳ, v, x, Φ, Ω, R, n̂, λ̂, ℓ̂, γₚₙ, r, r₀′
    using PostNewtonian: L⃗_N, χ⃗₁, χ⃗₂, χ₁ˡ, χ₂ˡ, χ₁, χ₂, χₑ, χₚ, S⃗₁, S⃗₂, S⃗, Σ⃗
    using PostNewtonian: Λ₁, Λ₂, κ₁, κ₂, λ₁, λ₂, Λ̃, ℰ, ℰ′, ℱ, h, v̇ₜ₁, v̇ₜ₄, v̇ₜ₅
    using PostNewtonian.PNVariables: χ₁ˣ, χ₁ʸ, χ₁ᶻ, χ₂ˣ, χ₂ʸ, χ₂ᶻ, Rʷ, Rˣ, Rʸ, Rᶻ
    using PostNewtonian.PNVariables: Sⁿ, Sλ, Sˡ, Σⁿ, Σλ, Σˡ
    using PostNewtonian: γₚₙ′, r′, Ω⃗ᵪ₁, Ω⃗ᵪ₂, Ω⃗ₚ, Ṁ₁, Ṁ₂, Ṡ₁, Ṡ₂, Ψ_M, Ω_ISCO, τ
    using PostNewtonian: Ω_ud₊, Ω_ud₋, χ⃗̇ₐ₁, χ⃗̇ₐ₂
    using PostNewtonian.PNExpressions: Γ, ϖ⃗ₛₛ
    using Quaternionic: 𝐤

    approximation = PNApproximation()
    value(q) = binary -> q(binary, approximation)
    negated(q) = binary -> -q(binary, approximation)

    # What each quantity of the swapped binary equals, as a function of the original.
    partners = (
        (M₁, M₂),
        (χ⃗₁, χ⃗₂),
        (χ₁ˡ, χ₂ˡ),
        (χ₁, χ₂),
        (S⃗₁, S⃗₂),
        (χ₁ˣ, χ₂ˣ),
        (χ₁ʸ, χ₂ʸ),
        (χ₁ᶻ, χ₂ᶻ),
        (Λ₁, Λ₂),
        (κ₁, κ₂),
        (λ₁, λ₂),
        (Ω⃗ᵪ₁, Ω⃗ᵪ₂),
        (Ṁ₁, Ṁ₂),
        (Ṡ₁, Ṡ₂),
        (χ⃗̇ₐ₁, χ⃗̇ₐ₂),
    )
    even = (G, c, M, μ, ν, ℳ, v, x, Ω, ℓ̂, γₚₙ, r, r₀′, L⃗_N, χₑ, χₚ, S⃗, Sˡ, Σⁿ, Σλ, Λ̃)
    even = (even..., ℰ, ℰ′, ℱ, v̇ₜ₁, v̇ₜ₄, v̇ₜ₅, Γ, γₚₙ′, r′, Ω⃗ₚ, ϖ⃗ₛₛ, Ω_ISCO, τ, Ω_ud₊, Ω_ud₋)
    odd = (δ, n̂, λ̂, Σ⃗, Sⁿ, Sλ, Σˡ)
    table = Dict{Any,Any}()
    for (a, b) ∈ partners
        table[a] = value(b)
        table[b] = value(a)
    end
    foreach(q -> table[q] = value(q), even)
    foreach(q -> table[q] = negated(q), odd)
    for ℓ ∈ 2:4, m ∈ (-ℓ):ℓ
        table[h[ℓ, m]] = binary -> (-1)^m * h[ℓ, m](binary, approximation)
        table[Ψ_M[ℓ, m]] = binary -> (-1)^m * Ψ_M[ℓ, m](binary, approximation)
    end
    table[Φ] = binary -> Φ(binary) + π
    table[R] = binary -> R(binary) * 𝐤
    table[Rʷ] = negated(Rᶻ)
    table[Rˣ] = value(Rʸ)
    table[Rʸ] = negated(Rˣ)
    table[Rᶻ] = value(Rʷ)
    @test Set(keys(table)) == Set(quantities)

    # After a second swap, the phase has gained 2π, and the rotor and its components
    # have changed sign.
    twice = Dict{Any,Any}(q => value(q) for q ∈ quantities)
    twice[Φ] = binary -> Φ(binary) + π + π
    foreach(q -> twice[q] = negated(q), (R, Rʷ, Rˣ, Rʸ, Rᶻ))
    black_holes_only = (Ω⃗ᵪ₁, Ω⃗ᵪ₂, Ω⃗ₚ, ϖ⃗ₛₛ, Ṁ₁, Ṁ₂, Ṡ₁, Ṡ₂, χ⃗̇ₐ₁, χ⃗̇ₐ₂)
    black_holes_only = (black_holes_only..., v̇ₜ₁, v̇ₜ₄, v̇ₜ₅)
    # The effective spins of Buonanno et al. (2012) are real only for `κ₁ κ₂ ≤ 1`, so the
    # modes with `ℓ = 2`, whose spin terms use them, raise a `DomainError` for this star.
    black_holes_only = (black_holes_only..., (h[2, m] for m ∈ -2:2)...)

    for T ∈ (Float64, BigFloat)
        ϵ = 8eps(T)
        binaries = (
            circular(T),
            spherical(T),
            BHNS(spherical(T).state, NeutronStar(T(400), T(6), T(12))),
        )
        for binary ∈ binaries
            S = typeof(binary.state)
            once, again = swapped(binary), swapped(swapped(binary))
            refused = Any[]
            for q ∈ quantities
                expected = try
                    table[q](binary)
                catch e
                    e isa IncompatibleBinary || e isa DomainError || rethrow()
                    push!(refused, q)
                    continue
                end
                if isstored(q, S)
                    @test q(once) == expected
                else
                    # On the swapped binary, the frequencies of the up–down instability
                    # take the sixth power of `1 - 1/q`, which multiplies its rounding.
                    tolerance = q ∈ (Ω_ud₊, Ω_ud₋) ? 16ϵ : ϵ
                    @test q(once, approximation) ≈ expected rtol = tolerance
                end
                @test q(again, approximation) ≈ twice[q](binary) rtol = ϵ
            end
            expected_refusals = isbinaryblackhole(binary) ? () : black_holes_only
            @test Set(refused) == Set((Ω_ISCO, expected_refusals...))
        end
    end
    @test Λ₁(swapped(BHNS(circular().state, NeutronStar(400, 6, 12)))) == 400
end
