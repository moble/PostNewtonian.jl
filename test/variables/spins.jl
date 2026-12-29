@testmodule TippedSpins begin
    # A state whose spins are not along `ℓ̂`, for the tests of the spins of the vocabulary.
    # The package's one state so far, `Quasicircular`, has its spins along `ℓ̂`.  This state
    # stores the masses, `v`, and `Φ`, and its frame turns about ẑ by `Φ`, as that of
    # `Quasicircular` does.  Its spins have fixed components in the frame,
    # `χ⃗₁ = 3ℓ̂/10 + n̂/5 - λ̂/10` and `χ⃗₂ = -ℓ̂/5 - 3n̂/10 + 2λ̂/5`, so their components along
    # `ℓ̂` are computed by the formulas of the vocabulary rather than stored.  Its orbit
    # isn't eccentric, so the pages of the papers on such orbits accept it.
    using PostNewtonian: PostNewtonian, @formulas, BinaryState, NoneccentricOrbit

    struct Tipped{T} <: BinaryState{4,T}
        M₁::T
        M₂::T
        v::T
        Φ::T
    end
    PostNewtonian.orbit_trait(::Type{<:Tipped}) = NoneccentricOrbit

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

@testitem "Each spin is `G M² χ⃗ / c`; `Σ⃗` has Blanchet's sign" setup = [VocabularySamples] begin
    # The spin of a body is its angular momentum, `S⃗₁ = G M₁² χ⃗₁ / c`, as the LVK defines
    # it.  The two are combined as in Eq. (3.1) of Bohé et al. (2012), into
    # `S⃗ = S⃗₁ + S⃗₂` and `Σ⃗ = M (S⃗₂/M₂ - S⃗₁/M₁)`.  The sign of `Σ⃗` is a matter of convention,
    # so this item checks it where one body does not spin: `Σ⃗` is then `M/M₂` times `S⃗₂`, or
    # `-M/M₁` times `S⃗₁`.  Each vector is compared to within `ϵ = 8eps(T)` of its length, in
    # four number types.  Doubling both masses multiplies each spin by 4, exactly, because a
    # spin has the dimension of a mass squared when `G = c = 1`.  The spins of Bohé et al.
    # are `c` times these, so their values are the same, exactly.  A failure means that the
    # spins in every formula would be wrong by a power of a mass or in sign.
    using PostNewtonian: BoheEtAl2012
    using PostNewtonian: M₁, M₂, M, χ⃗₁, χ⃗₂, S⃗₁, S⃗₂, S⃗, Σ⃗, numbertype

    spins = ((3//10, -1//5), (0, 1//2), (-7//10, 0), (0, 0))
    paper = (BoheEtAl2012.S⃗₁, BoheEtAl2012.S⃗₂, BoheEtAl2012.S⃗, BoheEtAl2012.Σ⃗)
    for T ∈ number_types, (a₁, a₂) ∈ spins
        binary = sample(T; χ₁ˡ=a₁, χ₂ˡ=a₂)
        ϵ = 8eps(T)
        @test isapprox(S⃗₁(binary), M₁(binary)^2 * χ⃗₁(binary); rtol=ϵ)
        @test isapprox(S⃗₂(binary), M₂(binary)^2 * χ⃗₂(binary); rtol=ϵ)
        @test isapprox(S⃗(binary), S⃗₁(binary) + S⃗₂(binary); rtol=ϵ)
        a₁ == 0 && @test isapprox(Σ⃗(binary), M(binary) / M₂(binary) * S⃗₂(binary); rtol=ϵ)
        a₂ == 0 && @test isapprox(Σ⃗(binary), -M(binary) / M₁(binary) * S⃗₁(binary); rtol=ϵ)

        doubled = sample(T; M₁=12//10, M₂=8//10, χ₁ˡ=a₁, χ₂ˡ=a₂)
        for (q, p) ∈ zip((S⃗₁, S⃗₂, S⃗, Σ⃗), paper)
            @test q(doubled) == 4q(binary)
            @test numbertype(@inferred q(binary)) === T
            @test p(binary, PNApproximation()) == q(binary)
        end
    end
end

@testitem "The components of the spins along the frame rebuild them" setup = [
    VocabularySamples, TippedSpins
] begin
    # The vocabulary gives the component `χ₁ˡ = χ⃗₁ ⋅ ℓ̂` of each dimensionless spin, and the
    # page of Bohé et al. (2012) gives the components of the vectors `S⃗` and `Σ⃗` along the
    # frame, `Sₙ`, `Sλ`, and `Sₗ` along `n̂`, `λ̂`, and `ℓ̂`, and `Σₙ`, `Σλ`, and `Σₗ`, which
    # the pages of later papers import.  On the state `Tipped`, whose spins have fixed
    # components in the frame, each is a known fraction for every phase, and the components
    # along the three vectors of the frame add up to the vector again.  On a `Quasicircular`
    # binary the spins are along `ℓ̂`, so the components along `n̂` and `λ̂` vanish, and `Sₗ`
    # and `Σₗ` take the forms that formulas for aligned spins use.  Each value here is within
    # four roundings of its exact value, so `ϵ = 8eps(T)` is the tolerance, relative to the
    # value or, for a component that vanishes, to the spins, which are of order one.  A
    # failure means that a component is taken along the wrong vector of the frame.
    using PostNewtonian: M₁, M₂, M, χ₁ˡ, χ₂ˡ, n̂, λ̂, ℓ̂
    using PostNewtonian.BoheEtAl2012: S⃗, Σ⃗, Sₙ, Sλ, Sₗ, Σₙ, Σλ, Σₗ
    using .TippedSpins: Tipped

    approximation = PNApproximation()
    along(components, binary) = map(q -> q(binary, approximation), components)
    for T ∈ number_types, phase ∈ (0, 1, 2, 4, 6, -3)
        binary = Binary(Tipped(T(3//5), T(2//5), T(1//4), T(phase)))
        n, λ, ℓ = n̂(binary), λ̂(binary), ℓ̂(binary)
        ϵ = 8eps(T)
        @test χ₁ˡ(binary) ≈ 3//10 rtol = ϵ
        @test χ₂ˡ(binary) ≈ -1//5 rtol = ϵ
        a, b, c = along((Sₙ, Sλ, Sₗ), binary)
        @test a ≈ (3//5)^2 / 5 - 3 * (2//5)^2 / 10 rtol = ϵ
        @test b ≈ -(3//5)^2 / 10 + 2 * (2//5)^2 / 5 rtol = ϵ
        @test c ≈ 3 * (3//5)^2 / 10 - (2//5)^2 / 5 rtol = ϵ
        @test isapprox(a * n + b * λ + c * ℓ, S⃗(binary, approximation); rtol=ϵ)
        a, b, c = along((Σₙ, Σλ, Σₗ), binary)
        @test a ≈ (-3//10) * (2//5) - (1//5) * (3//5) rtol = ϵ
        @test b ≈ (2//5) * (2//5) + (1//10) * (3//5) rtol = ϵ
        @test c ≈ (-1//5) * (2//5) - (3//10) * (3//5) rtol = ϵ
        @test isapprox(a * n + b * λ + c * ℓ, Σ⃗(binary, approximation); rtol=ϵ)
    end

    for T ∈ number_types
        binary = sample(T)
        ϵ = 8eps(T)
        m₁, m₂, a₁, a₂ = M₁(binary), M₂(binary), χ₁ˡ(binary), χ₂ˡ(binary)
        @test all(a -> abs(a) ≤ ϵ, along((Sₙ, Sλ, Σₙ, Σλ), binary))
        @test Sₗ(binary, approximation) ≈ m₁^2 * a₁ + m₂^2 * a₂ rtol = ϵ
        @test Σₗ(binary, approximation) ≈ M(binary) * (m₂ * a₂ - m₁ * a₁) rtol = ϵ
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

    for T ∈ number_types, (m₁, m₂) ∈ ((6//10, 4//10), (1//2, 1//2), (7//3, 2//3))
        binary = sample(T; M₁=m₁, M₂=m₂, χ₁ˡ=3//10, χ₂ˡ=-1//5, Φ=1)
        exchanged = sample(T; M₁=m₂, M₂=m₁, χ₁ˡ=-1//5, χ₂ˡ=3//10, Φ=1 + T(π))
        ϵ = 8eps(T)
        @test isapprox(S⃗(exchanged), S⃗(binary); rtol=ϵ)
        @test isapprox(Σ⃗(exchanged), -Σ⃗(binary); rtol=ϵ)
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
