@testmodule TippedSpins begin
    # A state whose spins are not along `ℓ̂`, for the tests of the spins of the vocabulary.
    # The package's one state so far, `Quasicircular`, has its spins along `ℓ̂`.  This state
    # stores the masses, `v`, and `Φ`, and its frame turns about ẑ by `Φ`, as that of
    # `Quasicircular` does.  Its spins have fixed components in the frame,
    # `χ⃗₁ = 3ℓ̂/10 + n̂/5 - λ̂/10` and `χ⃗₂ = -ℓ̂/5 - 3n̂/10 + 2λ̂/5`, so their components along
    # `ℓ̂` are computed by the formulas of the vocabulary rather than stored.
    using PostNewtonian: PostNewtonian, @formulas, BinaryState

    struct Tipped{T} <: BinaryState{4,T}
        M₁::T
        M₂::T
        v::T
        Φ::T
    end

    @formulas module TippedVariables
    import PostNewtonian: R, χ⃗₁, χ⃗₂, Φ, n̂, λ̂, ℓ̂
    import Quaternionic: 𝐤
    import ..Tipped
    iscompatible(binary, approximation) = true
    @variable R(binary::Binary{<:Tipped}) = exp(Φ / 2 * 𝐤)
    @variable χ⃗₁(binary::Binary{<:Tipped}) = 3 / 10 * ℓ̂ + 1 / 5 * n̂ - 1 / 10 * λ̂
    @variable χ⃗₂(binary::Binary{<:Tipped}) = -1 / 5 * ℓ̂ - 3 / 10 * n̂ + 2 / 5 * λ̂
    end
end

@testitem "Each spin is `G M² χ⃗`; `Σ⃗` has Blanchet's sign" setup = [VocabularySamples] begin
    # The spin of a body is `S⃗₁ = G M₁² χ⃗₁`, in which a power of `1/c` is not hidden, as in
    # Bohé et al. (2012), whose formulas the package loads.  Eq. (3.1) of that paper defines
    # `S⃗ = S⃗₁ + S⃗₂` and `Σ⃗ = M (S⃗₂/M₂ - S⃗₁/M₁)`.  The sign of `Σ⃗` is a matter of convention,
    # so this item checks it where one body does not spin: `Σ⃗` is then `M/M₂` times `S⃗₂`, or
    # `-M/M₁` times `S⃗₁`.  Each vector is compared to within `ϵ = 8eps(T)` of its length, in
    # four number types.  Doubling both masses multiplies each spin by 4, exactly, because a
    # spin has the dimension of a mass squared.  A failure means that the spins in every
    # formula would be wrong by a power of a mass or in sign.
    using PostNewtonian: M₁, M₂, M, χ⃗₁, χ⃗₂, S⃗₁, S⃗₂, S⃗, Σ⃗, numbertype

    spins = ((3//10, -1//5), (0, 1//2), (-7//10, 0), (0, 0))
    for T ∈ number_types, (a₁, a₂) ∈ spins
        binary = sample(T; χ₁ˡ=a₁, χ₂ˡ=a₂)
        ϵ = 8eps(T)
        @test isapprox(S⃗₁(binary), M₁(binary)^2 * χ⃗₁(binary); rtol=ϵ)
        @test isapprox(S⃗₂(binary), M₂(binary)^2 * χ⃗₂(binary); rtol=ϵ)
        @test isapprox(S⃗(binary), S⃗₁(binary) + S⃗₂(binary); rtol=ϵ)
        a₁ == 0 && @test isapprox(Σ⃗(binary), M(binary) / M₂(binary) * S⃗₂(binary); rtol=ϵ)
        a₂ == 0 && @test isapprox(Σ⃗(binary), -M(binary) / M₁(binary) * S⃗₁(binary); rtol=ϵ)

        doubled = sample(T; M₁=12//10, M₂=8//10, χ₁ˡ=a₁, χ₂ˡ=a₂)
        for q ∈ (S⃗₁, S⃗₂, S⃗, Σ⃗)
            @test q(doubled) == 4q(binary)
            @test numbertype(@inferred q(binary)) === T
        end
    end
end

@testitem "The components of the spins along the frame rebuild them" setup = [
    VocabularySamples, TippedSpins
] begin
    # The vocabulary gives the components of the spins along the frame: `χ₁ˡ = χ⃗₁ ⋅ ℓ̂`,
    # and, as notation that papers share, `Sⁿ`, `Sˡ`, `Σⁿ`, and `Σˡ` along `n̂` and `ℓ̂`.
    # On the state `Tipped`, whose spins have fixed components in the frame, each is a known
    # fraction for every phase, and the components along the three vectors of the frame add
    # up to the vector again.  On a `Quasicircular` binary the spins are along `ℓ̂`, so `Sⁿ`
    # and `Σⁿ` vanish and `Sˡ` and `Σˡ` take the forms that formulas for aligned spins use.
    # Each value here is within four roundings of its exact value, so `ϵ = 8eps(T)` is the
    # tolerance, relative to the value or, for a component that vanishes, to the spins,
    # which are of order one.  A failure means that a component is taken along the wrong
    # vector of the frame.
    using PostNewtonian: M₁, M₂, M, χ₁ˡ, χ₂ˡ, S⃗, Σ⃗, n̂, λ̂, ℓ̂
    using PostNewtonian.PNVariables: Sⁿ, Sˡ, Σⁿ, Σˡ
    using .TippedSpins: Tipped
    using LinearAlgebra: ⋅

    for T ∈ number_types, phase ∈ (0, 1, 2, 4, 6, -3)
        binary = Binary(Tipped(T(3//5), T(2//5), T(1//4), T(phase)))
        n, λ, ℓ = n̂(binary), λ̂(binary), ℓ̂(binary)
        ϵ = 8eps(T)
        @test χ₁ˡ(binary) ≈ 3//10 rtol = ϵ
        @test χ₂ˡ(binary) ≈ -1//5 rtol = ϵ
        @test Sⁿ(binary) ≈ (3//5)^2 / 5 - 3 * (2//5)^2 / 10 rtol = ϵ
        @test Sˡ(binary) ≈ 3 * (3//5)^2 / 10 - (2//5)^2 / 5 rtol = ϵ
        @test Σⁿ(binary) ≈ (-3//10) * (2//5) - (1//5) * (3//5) rtol = ϵ
        @test Σˡ(binary) ≈ (-1//5) * (2//5) - (3//10) * (3//5) rtol = ϵ
        rebuilt = Sⁿ(binary) * n + (S⃗(binary) ⋅ λ) * λ + Sˡ(binary) * ℓ
        @test isapprox(rebuilt, S⃗(binary); rtol=ϵ)
        rebuilt = Σⁿ(binary) * n + (Σ⃗(binary) ⋅ λ) * λ + Σˡ(binary) * ℓ
        @test isapprox(rebuilt, Σ⃗(binary); rtol=ϵ)
    end

    for T ∈ number_types
        binary = sample(T)
        ϵ = 8eps(T)
        m₁, m₂, a₁, a₂ = M₁(binary), M₂(binary), χ₁ˡ(binary), χ₂ˡ(binary)
        @test abs(Sⁿ(binary)) ≤ ϵ && abs(Σⁿ(binary)) ≤ ϵ
        @test Sˡ(binary) ≈ m₁^2 * a₁ + m₂^2 * a₂ rtol = ϵ
        @test Σˡ(binary) ≈ M(binary) * (m₂ * a₂ - m₁ * a₁) rtol = ϵ
    end
end

@testitem "Exchanging the bodies negates `Σ⃗` but not `S⃗`" setup = [VocabularySamples] begin
    # The labels of the bodies are not ordered, so the total spin `S⃗` is unchanged when they
    # are exchanged and `Σ⃗` changes sign, as stated in its docstring.  The package does not
    # yet have `swapped` for a state, so the exchanged binary is made by hand, with the
    # masses and the spins exchanged and `π` added to the phase, which reverses `n̂` and
    # leaves `ℓ̂` alone.  `ℓ̂` is computed from the phase, so the comparisons are to within
    # `ϵ = 8eps(T)` of the length of each vector.  A failure means that the two bodies are
    # not treated alike by the spin variables, although their labels are arbitrary.
    using PostNewtonian: S⃗, Σ⃗
    using PostNewtonian.PNVariables: Sˡ, Σˡ

    for T ∈ number_types, (m₁, m₂) ∈ ((6//10, 4//10), (1//2, 1//2), (7//3, 2//3))
        binary = sample(T; M₁=m₁, M₂=m₂, χ₁ˡ=3//10, χ₂ˡ=-1//5, Φ=1)
        exchanged = sample(T; M₁=m₂, M₂=m₁, χ₁ˡ=-1//5, χ₂ˡ=3//10, Φ=1 + T(π))
        ϵ = 8eps(T)
        @test isapprox(S⃗(exchanged), S⃗(binary); rtol=ϵ)
        @test isapprox(Σ⃗(exchanged), -Σ⃗(binary); rtol=ϵ)
        @test Sˡ(exchanged) ≈ Sˡ(binary) rtol = ϵ
        @test Σˡ(exchanged) ≈ -Σˡ(binary) rtol = ϵ
    end
end

@testitem "Each spin variable has a public ASCII name" begin
    # A caller who cannot type `χ⃗₁` writes `chi1`.  Both spellings of every name of the
    # vocabulary are public, and neither is exported.  This item checks each pair of
    # names of the spins: that both are the same quantity, that each spelling is found
    # from the other, and that both are public but not exported.  A failure means that a
    # keyword or an import would reach the wrong quantity, or that a name is missing from
    # the public names or is exported.
    using PostNewtonian: PostNewtonian, ascii_name, unicode_name

    pairs = (
        :χ⃗₁ => :chi1,
        :χ⃗₂ => :chi2,
        :χ₁ˡ => :chi1_ell,
        :χ₂ˡ => :chi2_ell,
        :S⃗₁ => :S1,
        :S⃗₂ => :S2,
        :S⃗ => :total_spin,
        :Σ⃗ => :Sigma,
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

@testitem "The notation that papers share stays out of the package's names" begin
    # The components `Sⁿ`, `Sˡ`, `Σⁿ`, and `Σˡ` are defined once in the vocabulary, so
    # that every paper that uses them names the same quantity, but the package itself does
    # not use them, so they are not public and are not brought into `PostNewtonian`.  This
    # item checks both for each of them.  A failure means that the notation of the papers
    # has entered the names that a user sees.
    using PostNewtonian: PostNewtonian, PNVariables

    for name ∈ (:Sⁿ, :Sˡ, :Σⁿ, :Σˡ)
        @test isdefined(PNVariables, name) && !Base.ispublic(PNVariables, name)
        @test !isdefined(PostNewtonian, name)
    end
end
