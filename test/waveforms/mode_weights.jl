@testitem "mode_weights! writes the modes in the order of ℓ, then m" setup = [
    VocabularySamples
] begin
    # `mode_weights!(w, family, binary, approximation; ℓₘᵢₙ, ℓₘₐₓ)` fills `w` with the
    # members of `family`, such as the strain `h[ℓ, m]`, for `ℓ` from `ℓₘᵢₙ` through `ℓₘₐₓ`
    # and, for each `ℓ`, `m` from `-ℓ` through `ℓ`, which is the order of the mode weights
    # of SphericalFunctions.jl.  The spin weight of `h` is -2, and a mode of spin weight `s`
    # exists only where `ℓ ≥ |s|`, so the modes with `ℓ < 2` are zero.  `h!` is
    # `mode_weights!` for the family `h`.  This item builds the expected vector by that rule
    # from the members of `h`, and compares it exactly with what `mode_weights!` and `h!`
    # write, for ranges of `ℓ` that start at 0, 2, and 3, under two approximations, in four
    # number types.  A failure means that a mode would be stored where another is expected,
    # or computed under a different approximation.
    using PostNewtonian: h, h!, mode_weights!, spin_weight

    @test spin_weight(h) == -2
    expected(binary, a, ℓₘᵢₙ, ℓₘₐₓ) = [
        ℓ < 2 ? zero(h[2, 2](binary, a)) : h[ℓ, m](binary, a) for ℓ ∈ ℓₘᵢₙ:ℓₘₐₓ for
        m ∈ (-ℓ):ℓ
    ]
    approximations = (PNApproximation(), PNApproximation((default=7//2, waveform=1)))
    for T ∈ number_types, a ∈ approximations
        binary = black_holes(T)
        ranges = T ∈ (Float64, BigFloat) ? ((0, 3), (2, 8), (3, 5)) : ((0, 3), (2, 4))
        for (ℓₘᵢₙ, ℓₘₐₓ) ∈ ranges
            w = zeros(Complex{T}, (ℓₘₐₓ + 1)^2 - ℓₘᵢₙ^2)
            @test mode_weights!(w, h, binary, a; ℓₘᵢₙ, ℓₘₐₓ) === w
            @test w == expected(binary, a, ℓₘᵢₙ, ℓₘₐₓ)
            @test all(iszero, w[1:max(0, 4 - ℓₘᵢₙ ^ 2)])
            fill!(w, NaN)
            @test h!(w, binary, a; ℓₘᵢₙ, ℓₘₐₓ) == expected(binary, a, ℓₘᵢₙ, ℓₘₐₓ)
        end
    end
end

@testitem "The modes run over 0 ≤ ℓₘᵢₙ ≤ ℓₘₐₓ, one entry per mode" setup = [
    VocabularySamples
] begin
    # The modes from `ℓₘᵢₙ` through `ℓₘₐₓ` number `(ℓₘₐₓ + 1)² - ℓₘᵢₙ²`, because each `ℓ`
    # has `2ℓ + 1` modes, and they need `0 ≤ ℓₘᵢₙ ≤ ℓₘₐₓ`.  The internal function
    # `mode_count` counts them and checks that condition, and `mode_weights!` raises an
    # `ArgumentError` for a vector of any other length.  This item compares `mode_count`
    # with the sum of `2ℓ + 1` exactly, and checks each error, with the values given in its
    # message.  A failure means that a vector of the wrong length could be filled in part,
    # or that a range of `ℓ` that does not exist would be accepted.
    using PostNewtonian: PostNewtonian, h, h!, mode_weights!

    mode_count = PostNewtonian.mode_count
    for ℓₘᵢₙ ∈ 0:4, ℓₘₐₓ ∈ ℓₘᵢₙ:8
        @test mode_count(ℓₘᵢₙ, ℓₘₐₓ) == sum(2ℓ + 1 for ℓ ∈ ℓₘᵢₙ:ℓₘₐₓ)
    end
    for (ℓₘᵢₙ, ℓₘₐₓ) ∈ ((3, 2), (-1, 2), (-2, -1))
        @test_throws ArgumentError mode_count(ℓₘᵢₙ, ℓₘₐₓ)
        @test_throws "Got `ℓₘᵢₙ = $ℓₘᵢₙ` and `ℓₘₐₓ = $ℓₘₐₓ`." mode_count(ℓₘᵢₙ, ℓₘₐₓ)
    end

    binary = black_holes()
    a = PNApproximation()
    for n ∈ (4, 6, 21)
        w = zeros(ComplexF64, n)
        @test_throws ArgumentError h!(w, binary, a; ℓₘₐₓ=2)
        @test_throws "Got `$n` entries" mode_weights!(w, h, binary, a; ℓₘₐₓ=2)
    end
    @test_throws "`0 ≤ ℓₘᵢₙ ≤ ℓₘₐₓ`" h!(zeros(ComplexF64, 5), binary, a; ℓₘᵢₙ=3, ℓₘₐₓ=2)
end
