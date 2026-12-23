@testitem "The combinations of the masses agree with one another" setup = [
    VocabularySamples
] begin
    # The vocabulary defines four combinations of the masses `M₁` and `M₂`: the total mass
    # `M`, the reduced mass `μ`, the reduced mass ratio `ν`, and the ratio `δ` of the
    # difference of the masses to the total mass.  Each is defined from the two masses
    # alone, and this item checks identities that tie them to one another, which hold
    # exactly in real numbers, on five pairs of masses in four number types.  The two sides
    # differ by at most one rounding in every case here, so `ϵ = 8eps(T)` is ample; a
    # mistaken formula, such as `μ = M₁ M₂ / M²`, would be wrong by a factor of the total
    # mass or of a mass ratio.  Each value also has the number type of the binary, inferred
    # by the compiler.
    using PostNewtonian: M₁, M₂, M, μ, ν, δ

    masses = ((6//10, 4//10), (30, 10), (1//2, 1//2), (7//3, 2//3), (1//3, 1//5))
    for T ∈ number_types, (m₁, m₂) ∈ masses
        binary = sample(T; M₁=m₁, M₂=m₂)
        ϵ = 8eps(T)
        @test μ(binary) ≈ ν(binary) * M(binary) rtol = ϵ
        @test M₁(binary) ≈ M(binary) * (1 + δ(binary)) / 2 rtol = ϵ
        @test M₂(binary) ≈ M(binary) * (1 - δ(binary)) / 2 rtol = ϵ
        for q ∈ (M, μ, ν, δ)
            @test (@inferred q(binary)) isa T
        end
    end
end

@testitem "The chirp mass is ν^(3/5) M" setup = [VocabularySamples] begin
    # The chirp mass `ℳ = (M₁ M₂)^(3/5) / M^(1/5)` of the LVK equals `ν^(3/5) M`, where `ν`
    # is the reduced mass ratio and `M` the total mass.  This item checks that identity on
    # five pairs of masses in four number types.  The two sides differ only by a few
    # roundings in the powers, so `ϵ = 8eps(T)` holds, while a wrong exponent or a wrong
    # mass in the formula would be wrong by a factor of a mass ratio or of the total mass.
    # Each value also has the number type of the binary, inferred by the compiler.
    using PostNewtonian: M, ν, ℳ

    masses = ((6//10, 4//10), (30, 10), (1//2, 1//2), (7//3, 2//3), (1//3, 1//5))
    for T ∈ number_types, (m₁, m₂) ∈ masses
        binary = sample(T; M₁=m₁, M₂=m₂)
        ϵ = 8eps(T)
        @test ℳ(binary) ≈ ν(binary)^(3//5) * M(binary) rtol = ϵ
        @test (@inferred ℳ(binary)) isa T
    end
end

@testitem "The reduced mass ratio is largest, 1/4, at equal masses" setup = [
    VocabularySamples
] begin
    # Papers write the factor `√(1 - 4ν)` as `δ` and expand in `ν` on the understanding
    # that `ν ≤ 1/4`.  Both rest on the identity `δ² + 4ν = 1`, which this item checks to
    # within `ϵ = 8eps(T)` on several mass ratios in four number types, with `ν ≤ 1/4`
    # itself and `ν ≈ 1/4` at equal masses.  The maximum is also checked with dual
    # numbers: along a change of the masses that keeps the total mass fixed, the
    # derivative of `ν` at equal masses is zero, exactly, because the derivative of the
    # product of the masses cancels exactly.  A failure means that `ν` or `δ` is not the
    # combination that papers mean.
    using PostNewtonian: ν, δ
    using ForwardDiff: Dual, partials

    for T ∈ number_types
        ϵ = 8eps(T)
        for ratio ∈ (1, 11//10, 2, 4, 10, 1//3)
            binary = sample(T; M₁=ratio, M₂=1)
            @test δ(binary)^2 + 4ν(binary) ≈ 1 rtol = ϵ
            @test ν(binary) ≤ 1//4
        end
        for m ∈ (1//2, 3//10, 7//3)
            @test ν(sample(T; M₁=m, M₂=m)) ≈ 1//4 rtol = ϵ
        end
    end

    for m ∈ (0.5, 0.3, 7 / 3)
        numbers = (Dual(m, 1.0), Dual(m, -1.0), Dual.((0.3, -0.2, 0.25, 1.0), 0.0)...)
        @test partials(ν(Binary(Quasicircular(numbers...))))[1] == 0
    end
end

@testitem "Only `δ` changes when the bodies are exchanged" setup = [VocabularySamples] begin
    # The labels of the bodies are not ordered, so a combination of the masses is either
    # unchanged when they are exchanged, as `M`, `μ`, `ν`, and the chirp mass `ℳ` are, or
    # changes sign, as the mass difference ratio `δ` does.  The package does not yet have
    # `swapped` for a state, so this item makes the exchanged binary by hand, with the spins
    # exchanged and `π` added to the phase.
    # Addition and multiplication of floating-point numbers commute, and `a - b` is exactly
    # `-(b - a)`, so the comparisons are exact.  A failure means that the two bodies are not
    # treated alike by a combination of the masses, although their labels are arbitrary.
    using PostNewtonian: M, μ, ν, δ, ℳ

    masses = ((6//10, 4//10), (30, 10), (1//2, 1//2), (7//3, 2//3), (1//3, 1//5))
    for T ∈ number_types, (m₁, m₂) ∈ masses
        binary = sample(T; M₁=m₁, M₂=m₂, χ₁ˡ=3//10, χ₂ˡ=-1//5, Φ=1)
        exchanged = sample(T; M₁=m₂, M₂=m₁, χ₁ˡ=-1//5, χ₂ˡ=3//10, Φ=1 + T(π))
        @test M(exchanged) == M(binary)
        @test μ(exchanged) == μ(binary)
        @test ν(exchanged) == ν(binary)
        @test δ(exchanged) == -δ(binary)
        @test ℳ(exchanged) == ℳ(binary)
    end
end

@testitem "Each combination of the masses scales with its dimension" setup = [
    VocabularySamples
] begin
    # With `G = c = 1`, a mass is a dimension of its own, so `M` and `μ` are proportional to
    # the scale of the masses, and `ν` and `δ` are independent of it.  Doubling both masses
    # is exact in binary floating point, so the first part compares exactly; a formula with
    # a wrong power of a mass would be wrong by a factor of 2.  The second part is Euler's
    # theorem for a function homogeneous of degree `k`: the derivative along the masses
    # themselves, taken with dual numbers, is `k` times the value.  It holds to within `ϵ =
    # 8eps()`, relative to the value where `k = 1` and absolute where `k = 0`, because that
    # derivative is then a sum of terms of order one that cancel.
    using PostNewtonian: M₁, M₂, M, μ, ν, δ
    using ForwardDiff: Dual, value, partials

    proportional = (M₁, M₂, M, μ)
    independent = (ν, δ)
    masses = ((6//10, 4//10), (30, 10), (1//2, 1//2), (7//3, 2//3), (1//3, 1//5))
    for T ∈ number_types, (m₁, m₂) ∈ masses
        binary = sample(T; M₁=m₁, M₂=m₂)
        doubled = sample(T; M₁=2m₁, M₂=2m₂)
        for q ∈ proportional
            @test q(doubled) == 2q(binary)
        end
        for q ∈ independent
            @test q(doubled) == q(binary)
        end
    end

    ϵ = 8eps()
    for (m₁, m₂) ∈ ((0.6, 0.4), (30.0, 10.0), (0.5, 0.5), (7 / 3, 2 / 3))
        numbers = (Dual(m₁, m₁), Dual(m₂, m₂), Dual.((0.3, -0.2, 0.25, 1.0), 0.0)...)
        binary = Binary(Quasicircular(numbers...))
        for q ∈ proportional
            @test partials(q(binary))[1] ≈ value(q(binary)) rtol = ϵ
        end
        for q ∈ independent
            @test abs(partials(q(binary))[1]) ≤ ϵ
        end
    end
end

@testitem "Each combination of the masses has a public ASCII name" begin
    # A caller who cannot type `M₁` writes `M1`.  Both spellings of every name of the
    # vocabulary are public, and neither is exported, because a user may want the same names
    # for their own variables.  This item checks each pair of names of the masses:  that
    # both are the same quantity, that each spelling is found from the other, and that both
    # are public but not exported.  A failure means that a keyword or an import would reach
    # the wrong quantity, or that a name is missing from the public names or is exported.
    using PostNewtonian: PostNewtonian, ascii_name, unicode_name

    pairs = (
        :M₁ => :M1,
        :M₂ => :M2,
        :M => :total_mass,
        :μ => :reduced_mass,
        :ν => :reduced_mass_ratio,
        :δ => :mass_difference_ratio,
        :ℳ => :chirp_mass,
    )
    for (unicode, ascii) ∈ pairs
        @test getglobal(PostNewtonian, ascii) === getglobal(PostNewtonian, unicode)
        @test ascii_name(unicode) === ascii
        @test unicode_name(ascii) === unicode
        for name ∈ (unicode, ascii)
            @test Base.ispublic(PostNewtonian, name)
            @test !Base.isexported(PostNewtonian, name)
        end
    end
end
