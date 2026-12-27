@testitem "The validity of a binary is positive only inside its bounds" setup = [
    VocabularySamples
] begin
    # `validity(binary)` gives four named numbers, each positive while the binary is
    # physically valid: the masses `M₁` and `M₂`, and `χ₁deficit = 1 - |χ⃗₁|²` and
    # `χ₂deficit = 1 - |χ⃗₂|²` for the spins.  The termination of every scheme includes
    # them, so an evolution stops where one of them stops being positive.  This item
    # checks, in four number types, that each is positive inside its bounds, that
    # `χ₁deficit` and `χ₂deficit` are `1 - χ²` for spins along `ℓ̂`, that they vanish where
    # a spin has the magnitude 1, to within `ϵ = 8eps(T)`, since `ℓ̂` is a unit vector only
    # to within a few roundings, and that each is negative beyond its bound.  A failure
    # means that an evolution would go on with a binary that is not physical, or stop with
    # one that is.
    using PostNewtonian: validity

    for T ∈ number_types
        ϵ = 8eps(T)
        inside = validity(sample(T; M₁=6//10, M₂=4//10, χ₁ˡ=3//10, χ₂ˡ=-1//5))
        @test keys(inside) === (:M₁, :M₂, :χ₁deficit, :χ₂deficit)
        @test all(>(0), inside)
        @test inside.χ₁deficit ≈ 1 - (3//10)^2 rtol = ϵ
        @test inside.χ₂deficit ≈ 1 - (1//5)^2 rtol = ϵ
        @test (@inferred validity(sample(T))) isa
            NamedTuple{(:M₁, :M₂, :χ₁deficit, :χ₂deficit),NTuple{4,T}}

        for phase ∈ (0, 1, 2, 4, 6, -3)
            edge = validity(sample(T; χ₁ˡ=1, χ₂ˡ=-1, Φ=phase))
            @test abs(edge.χ₁deficit) ≤ ϵ && abs(edge.χ₂deficit) ≤ ϵ
            beyond = validity(sample(T; χ₁ˡ=-101//100, χ₂ˡ=101//100, Φ=phase))
            @test beyond.χ₁deficit < 0 && beyond.χ₂deficit < 0
        end
        @test validity(sample(T; M₁=0)).M₁ == 0
        @test validity(sample(T; M₂=0)).M₂ == 0
        @test validity(sample(T; M₁=-1//10)).M₁ < 0
        @test validity(sample(T; M₂=-1//10)).M₂ < 0
    end
end

@testitem "The validity of a nonspinning binary has finite derivatives" begin
    # The validity of a spin is `1 - |χ⃗|²` and not `1 - |χ⃗|`, because the derivative of
    # the magnitude is infinite where the spin is zero, so dual numbers on a binary
    # without spins would give a derivative that is not a number.  This item takes the
    # derivative of the validity with respect to every stored number at once, with dual
    # numbers, on a binary whose spins are zero, and checks that every derivative is
    # finite; the derivative of `χ₁deficit` with respect to the spin `χ₁ˡ` is `-2χ₁ˡ`,
    # which is exactly zero there and is `-0.6` at `χ₁ˡ = 0.3`, to within `ϵ = 8eps()`.  A
    # failure means that an evolution in dual numbers, such as one that differentiates the
    # waveform by an initial value, would fill with `NaN` for every binary without spins.
    using PostNewtonian: validity
    using ForwardDiff: Dual, partials

    for spin ∈ (0.0, 0.3)
        values = (0.6, 0.4, spin, 0.0, 0.25, 1.0)
        seeded = ntuple(i -> Dual(values[i], ntuple(j -> float(i == j), 6)...), 6)
        everything = Binary(Quasicircular(seeded...))
        @test all(number -> all(isfinite, partials(number)), validity(everything))

        along_spin = Binary(Quasicircular(Dual.(values, (0, 0, 1, 0, 0, 0))...))
        @test partials(validity(along_spin).χ₁deficit)[1] ≈ -2spin atol = 8eps()
    end
end
