# The dimensions that the quantities of the package declare.

@testsnippet PackageQuantities begin
    # Every quantity that the package itself defines: those of the vocabulary, including
    # the shared notation, the package's expressions, and the rates of the TaylorT schemes.
    # A family stands for its members with `ℓ ≤ 4`.
    using PostNewtonian: PostNewtonian, Quantity, Family

    quantities = Any[]
    owners = (
        PostNewtonian.PNVariables, PostNewtonian.PNExpressions, PostNewtonian.TaylorTRates
    )
    for owner ∈ owners
        for name ∈ names(owner; all=true)
            q = isdefined(owner, name) ? getglobal(owner, name) : nothing
            q isa Quantity && push!(quantities, q)
            q isa Family && append!(quantities, [q[ℓ, m] for ℓ ∈ 2:4 for m ∈ (-ℓ):ℓ])
        end
    end
    unique!(quantities)
end

@testitem "dimension is declared for every quantity of the package" setup = [
    PackageQuantities, ToyFormulas
] begin
    # Every quantity of the vocabulary, every one of the package's expressions, and every
    # rate of the TaylorT schemes has a method of `dimension`, whether or not it has a
    # formula, and the toy state `Orbit` of the tests of `formulas/` stores quantities of a
    # toy vocabulary that do not.  The absolute tolerance of an evolution is made from the
    # dimension of each field of a state, so this item also checks the six fields of
    # `Quasicircular` exactly, and checks that the method for a field names the field and
    # the state in its error when the quantity does not declare one.  A failure means that a
    # quantity was added without a declaration, or that a missing declaration would not be
    # reported where it is needed.
    using PostNewtonian: dimension, Quasicircular, 𝐌, 𝐀, Dimensionless, ℰ′, v̇ₜ₁
    using .ToyFormulas: Orbit

    @test length(quantities) > 30
    @test ℰ′ ∈ quantities && v̇ₜ₁ ∈ quantities
    for q ∈ quantities
        @test applicable(dimension, q)
    end
    @test ntuple(i -> dimension(Quasicircular, i), 6) ===
        (𝐌, 𝐌, Dimensionless, Dimensionless, Dimensionless, 𝐀)
    @test_throws "stores\nneeds a method of `dimension`" dimension(Orbit, 1)
    @test_throws "Field: `M₁`" dimension(Orbit, 1)
end

@testitem "dimension of every quantity of the package is the one written out" setup = [
    PackageQuantities
] begin
    # The dimension of every quantity of the package is compared exactly with one written
    # out here, independently of the source, in the groups of the table on the units page.
    # Every exponent is compared, including those of angle and the powers of `G` and `c`
    # that the next item doesn't check, so a declaration that is wrong in any exponent
    # fails, and so does a quantity that is missing here.  Among them are the choices on
    # angle: `Φ` is `𝐀`, `Ω` is `𝐀 / 𝐓`, and a spin is `c` times an action per angle.
    using PostNewtonian: dimension, 𝐌, 𝐋, 𝐓, 𝐀, Dimensionless
    using PostNewtonian: G, c, M₁, M₂, M, μ, ν, δ, ℳ, v, x, γₚₙ, χ⃗₁, χ⃗₂, χ₁ˡ, χ₂ˡ
    using PostNewtonian: R, n̂, λ̂, ℓ̂, Φ, Ω, r, r₀′, S⃗₁, S⃗₂, S⃗, Σ⃗, ℰ, ℰ′, ℱ, h
    using PostNewtonian: v̇ₜ₁, v̇ₜ₄, v̇ₜ₅
    using PostNewtonian: χ₁, χ₂, χₑ, χₚ, L⃗_N, Λ₁, Λ₂, κ₁, κ₂, λ₁, λ₂, Λ̃
    using PostNewtonian.PNVariables: Sⁿ, Sλ, Sˡ, Σⁿ, Σλ, Σˡ
    using PostNewtonian.PNVariables: χ₁ˣ, χ₁ʸ, χ₁ᶻ, χ₂ˣ, χ₂ʸ, χ₂ᶻ, Rʷ, Rˣ, Rʸ, Rᶻ
    using PostNewtonian: γₚₙ′, r′, Ω⃗ᵪ₁, Ω⃗ᵪ₂, Ω⃗ₚ, Ṁ₁, Ṁ₂, Ṡ₁, Ṡ₂, Ψ_M, Ω_ISCO, τ
    using PostNewtonian: Ω_ud₊, Ω_ud₋, χ⃗̇ₐ₁, χ⃗̇ₐ₂
    using PostNewtonian.PNExpressions: Γ, ϖ⃗ₛₛ

    written = [
        (G,) => 𝐋^3 / (𝐌 * 𝐓^2),
        (c,) => 𝐋 / 𝐓,
        (M₁, M₂, M, μ, ℳ) => 𝐌,
        (ν, δ, v, x, γₚₙ, γₚₙ′, Γ) => Dimensionless,
        (χ⃗₁, χ⃗₂, χ₁ˡ, χ₂ˡ, χ₁, χ₂, χₑ, χₚ) => Dimensionless,
        (χ₁ˣ, χ₁ʸ, χ₁ᶻ, χ₂ˣ, χ₂ʸ, χ₂ᶻ) => Dimensionless,
        (R, n̂, λ̂, ℓ̂, Rʷ, Rˣ, Rʸ, Rᶻ) => Dimensionless,
        (Φ,) => 𝐀,
        (Ω, Ω⃗ᵪ₁, Ω⃗ᵪ₂, Ω⃗ₚ, ϖ⃗ₛₛ, Ω_ISCO, Ω_ud₊, Ω_ud₋) => 𝐀 / 𝐓,
        (r, r₀′, r′) => 𝐋,
        (S⃗₁, S⃗₂, S⃗, Σ⃗, Sⁿ, Sλ, Sˡ, Σⁿ, Σλ, Σˡ) => 𝐌 * 𝐋^3 / (𝐓^2 * 𝐀),
        (L⃗_N,) => 𝐌 * 𝐋^2 / (𝐓 * 𝐀),
        (Λ₁, Λ₂, Λ̃, κ₁, κ₂, λ₁, λ₂) => Dimensionless,
        (ℰ, ℰ′) => 𝐌 * 𝐋^2 / 𝐓^2,
        (ℱ,) => 𝐌 * 𝐋^2 / 𝐓^3,
        (Ṁ₁, Ṁ₂) => 𝐌 / 𝐓,
        (Ṡ₁, Ṡ₂) => 𝐌 * 𝐋^3 / (𝐓^3 * 𝐀),
        Tuple(h[ℓ, m] for ℓ ∈ 2:4 for m ∈ (-ℓ):ℓ) => 𝐋,
        Tuple(Ψ_M[ℓ, m] for ℓ ∈ 2:4 for m ∈ (-ℓ):ℓ) => 𝐌,
        (v̇ₜ₁, v̇ₜ₄, v̇ₜ₅, χ⃗̇ₐ₁, χ⃗̇ₐ₂) => 𝐓^-1,
        (τ,) => 𝐓,
    ]
    for (group, d) ∈ written, q ∈ group
        @test dimension(q) === d
    end
    @test Set(q for (group, d) ∈ written for q ∈ group) == Set(quantities)
end

@testitem "dimension gives how every quantity scales with the total mass" setup = [
    PackageQuantities, VocabularySamples, NonspinningStates
] begin
    # With `G = c = 1`, the value of a quantity of the dimension `d` is in the unit of mass
    # to the power `w = mass_dimension(d)`.  So a binary whose two masses are doubled, with
    # the same spins, `v`, and `Φ`, must give each quantity `2^w` times its value.
    # Doubling is exact in floating point, so the two values agree to within `ϵ = 8eps()`,
    # and a declaration that is wrong by one in `w` fails by a factor of 2.  This item
    # doesn't detect an error in the powers of `G` and `c`, or in the exponent of angle,
    # because those do not change `w`; the item above compares them.  Each quantity is
    # evaluated under the approximation that keeps every known term, on a binary of two
    # black holes, for which every one of them has a formula, except that the frequency
    # `Ω_ISCO` refuses a binary whose state has spins, so it is evaluated on the state
    # without spins of the tests of `src/pn_expressions`.  A quantity that is zero on this
    # binary would pass whatever its declaration, so it is not compared.  Those are the
    # tidal deformabilities of the black holes, the modes of the supermomentum `Ψ_M`
    # through `ℓ = 4` other than (2,0), (3,±3), (3,±1), (4,±4), and (4,0), and, with the
    # spins along `ℓ̂` until a state with precessing spins exists, the components `Sⁿ`,
    # `Sλ`, `Σⁿ`, and `Σλ` along `n̂` and `λ̂`, the precession spin `χₚ`, the components of
    # the spins and of the rotor along `𝐢` and `𝐣`, and the precession `Ω⃗ₚ` of the orbit
    # with its spin–spin part `ϖ⃗ₛₛ`.  The item requires exactly these lists, so it fails
    # when a quantity stops being zero or refusing.
    using PostNewtonian: dimension, mass_dimension, χₚ, Ω⃗ₚ, Ψ_M, Ω_ISCO, IncompatibleBinary
    using PostNewtonian: Λ₁, Λ₂, Λ̃
    using PostNewtonian.PNExpressions: ϖ⃗ₛₛ
    using PostNewtonian.PNVariables: Sⁿ, Sλ, Σⁿ, Σλ, χ₁ˣ, χ₁ʸ, χ₂ˣ, χ₂ʸ, Rˣ, Rʸ
    using .NonspinningStates: nonspinning

    ϵ = 8eps()
    approximation = PNApproximation()
    binary = black_holes(Float64)
    doubled = black_holes(Float64; M₁=2 * 6//10, M₂=2 * 4//10)
    spinless = nonspinning(Float64)
    spinless_doubled = nonspinning(Float64; M₁=2 * 6//10, M₂=2 * 4//10)
    vanishing = Any[]
    refused = Any[]
    for q ∈ quantities
        w = mass_dimension(dimension(q))
        pair = (binary, doubled)
        value = try
            q(binary, approximation)
        catch error
            error isa IncompatibleBinary || rethrow()
            push!(refused, q)
            pair = (spinless, spinless_doubled)
            q(spinless, approximation)
        end
        if iszero(value)
            push!(vanishing, q)
        else
            @test q(pair[2], approximation) ≈ 2.0^w * value rtol = ϵ
        end
    end
    @test refused == [Ω_ISCO]
    nonzero = [(2, 0), (3, 3), (3, 1), (3, -1), (3, -3), (4, 4), (4, 0), (4, -4)]
    modes = [Ψ_M[ℓ, m] for ℓ ∈ 2:4 for m ∈ (-ℓ):ℓ if (ℓ, m) ∉ nonzero]
    @test Set(vanishing) == Set([
        Sⁿ, Sλ, Σⁿ, Σλ, χₚ, χ₁ˣ, χ₁ʸ, χ₂ˣ, χ₂ʸ, Rˣ, Rʸ, Ω⃗ₚ, ϖ⃗ₛₛ, Λ₁, Λ₂, Λ̃, modes...
    ])
end
