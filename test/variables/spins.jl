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

@testitem "The magnitude of each spin is the length of its vector" setup = [
    VocabularySamples, TippedSpins
] begin
    # The magnitudes `χ₁ = √(χ⃗₁ ⋅ χ⃗₁)` and `χ₂` of the dimensionless spins are the LVK's
    # `χ₁` and `χ₂`.  On the state `Tipped`, whose spins have fixed components in the frame,
    # they are `√14/10` and `√29/10` for every phase, and on a `Quasicircular` binary they
    # are the absolute values of the components along `ℓ̂`, `3/10` and `1/5`, the second of
    # which checks that a negative component gives a positive magnitude.  Each value is
    # within a few roundings of the exact one, so `ϵ = 8eps(T)` detects a magnitude that
    # misses a component or is not a square root.  The squares `χ⃗₁²` and `χ⃗₂²` are compared
    # with the squares of the same numbers.
    using PostNewtonian: χ₁, χ₂, χ⃗₁², χ⃗₂²
    using .TippedSpins: Tipped

    for T ∈ number_types
        ϵ = 8eps(T)
        for phase ∈ (0, 1, 2, 4, 6, -3)
            binary = Binary(Tipped(T(3//5), T(2//5), T(1//4), T(phase)))
            @test χ₁(binary) ≈ √T(14) / 10 rtol = ϵ
            @test χ₂(binary) ≈ √T(29) / 10 rtol = ϵ
            @test χ⃗₁²(binary) ≈ 14//100 rtol = ϵ
            @test χ⃗₂²(binary) ≈ 29//100 rtol = ϵ
        end
        binary = sample(T)
        @test χ₁(binary) ≈ 3//10 rtol = ϵ
        @test χ₂(binary) ≈ 1//5 rtol = ϵ
        @test χ⃗₁²(binary) ≈ 9//100 rtol = ϵ
        @test χ⃗₂²(binary) ≈ 1//25 rtol = ϵ
        @test (@inferred χ₁(binary)) isa T
        @test (@inferred χ⃗₁²(binary)) isa T
    end
end

@testitem "The square of a spin has a derivative at zero spin" setup = [VocabularySamples] begin
    # The magnitude `χ₁ = √(χ⃗₁ ⋅ χ⃗₁)` has no derivative at zero spin, and a dual number gives
    # `NaN` there.  The square `χ⃗₁²` is a polynomial in the components, so its derivative
    # with respect to `χ₁ˡ` is `2χ₁ˡ`, which is exactly 0 at zero spin.  This item checks
    # both squares there and at `χ₁ˡ = 3/10`, and that the magnitude does give `NaN`, which
    # is the reason that the vocabulary has the squares.
    using ForwardDiff: derivative
    using PostNewtonian: χ₁, χ⃗₁², χ⃗₂²

    at(χ₁ˡ, χ₂ˡ) = Binary(Quasicircular(3//5, 2//5, χ₁ˡ, χ₂ˡ, 1//4, 1))
    for T ∈ number_types
        @test derivative(χ₁ˡ -> χ⃗₁²(at(χ₁ˡ, T(1//5))), zero(T)) == 0
        @test derivative(χ₂ˡ -> χ⃗₂²(at(T(3//10), χ₂ˡ)), zero(T)) == 0
        @test derivative(χ₁ˡ -> χ⃗₁²(at(χ₁ˡ, T(1//5))), T(3//10)) ≈ 6//10 rtol = 8eps(T)
        @test isnan(derivative(χ₁ˡ -> χ₁(at(χ₁ˡ, T(1//5))), zero(T)))
    end
end

@testitem "The effective spin weights the aligned components by mass" setup = [
    VocabularySamples, TippedSpins
] begin
    # The effective spin `χₑ = (M₁ χ₁ˡ + M₂ χ₂ˡ) / M` weights the components of the spins
    # along `ℓ̂` by the masses.  With the masses `3/5` and `2/5` and the components `3/10`
    # and `-1/5` of both the sample and the state `Tipped`, whose spins have components out
    # of the orbital plane as well, it is `(3/5 ⋅ 3/10 - 2/5 ⋅ 1/5) / 1 = 1/10`, and a mean
    # weighted by mass lies between `-max(χ₁, χ₂)` and `max(χ₁, χ₂)`.  The value is also the
    # same when the bodies are exchanged by hand, with the masses and the spins exchanged
    # and `π` added to the phase.  Each value is within a few roundings of the exact one,
    # so `ϵ = 8eps(T)` detects a wrong weight or a component taken along the wrong vector.
    using PostNewtonian: χ₁, χ₂, χₑ
    using .TippedSpins: Tipped

    for T ∈ number_types
        ϵ = 8eps(T)
        tipped = Binary(Tipped(T(3//5), T(2//5), T(1//4), T(1)))
        for binary ∈ (sample(T), tipped)
            @test χₑ(binary) ≈ 1//10 rtol = ϵ
            @test abs(χₑ(binary)) ≤ max(χ₁(binary), χ₂(binary))
        end
        exchanged = sample(T; M₁=2//5, M₂=3//5, χ₁ˡ=-1//5, χ₂ˡ=3//10, Φ=1 + T(π))
        @test χₑ(exchanged) ≈ χₑ(sample(T)) rtol = ϵ
    end
end

@testitem "The precession spin is the LVK's and is zero for aligned spins" setup = [
    VocabularySamples, TippedSpins
] begin
    # The LVK writes the precession spin for a heavier body 1, with the mass ratio
    # `q = M₂/M₁ ≤ 1`, as `χₚ = max(χ₁⊥, q (4q + 3) / (4 + 3q) χ₂⊥)`, where `χ₁⊥` is the
    # magnitude of the component of `χ⃗₁` in the orbital plane.  On the state `Tipped`,
    # `χ₁⊥ = √5/10` and `χ₂⊥ = 1/2`.  With the masses `3/5` and `2/5`, `q = 2/3` and the
    # lighter body wins, `χₚ = 17/54`; with the masses exchanged, body 2 is the heavier, and
    # its spin wins, `χₚ = 1/2`.  With the masses `9/10` and `1/10`, the heavier body 1
    # wins, `χₚ = √5/10`, and with them exchanged, body 2 wins again.  So the item checks
    # both the weights, whichever term is the larger, and that the heavier body is found
    # without regard to its label.  On a `Quasicircular` binary the spins lie along `ℓ̂`,
    # and `χₚ` is exactly 0, because the maximum in the numerator is of zeros.  Each value
    # is within a few roundings of the exact one, so `ϵ = 8eps(T)` detects a wrong weight.
    using PostNewtonian: χₚ
    using .TippedSpins: Tipped

    for T ∈ number_types
        ϵ = 8eps(T)
        for phase ∈ (0, 1, 2, 4, 6, -3)
            heavier_first = Binary(Tipped(T(3//5), T(2//5), T(1//4), T(phase)))
            heavier_second = Binary(Tipped(T(2//5), T(3//5), T(1//4), T(phase)))
            @test χₚ(heavier_first) ≈ 17//54 rtol = ϵ
            @test χₚ(heavier_second) ≈ 1//2 rtol = ϵ
            much_heavier_first = Binary(Tipped(T(9//10), T(1//10), T(1//4), T(phase)))
            much_heavier_second = Binary(Tipped(T(1//10), T(9//10), T(1//4), T(phase)))
            @test χₚ(much_heavier_first) ≈ √T(5) / 10 rtol = ϵ
            @test χₚ(much_heavier_second) ≈ 1//2 rtol = ϵ
        end
        @test χₚ(sample(T)) == 0
        @test (@inferred χₚ(sample(T))) isa T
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
        :χ₁ => :chi1_magnitude,
        :χ₂ => :chi2_magnitude,
        :χ⃗₁² => :chi1_squared,
        :χ⃗₂² => :chi2_squared,
        :χₑ => :chi_eff,
        :χₚ => :chi_p,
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

@testitem "The spins' stored components are those of `χ⃗₁` and `χ⃗₂`" setup = [
    VocabularySamples, TippedSpins
] begin
    # A state whose spins precess stores the components `χ₁ˣ`, `χ₁ʸ`, and `χ₁ᶻ` of the
    # spin `χ⃗₁` along the inertial axes, and the same three of `χ⃗₂`.  Each has a formula,
    # so every binary that supplies the spins supplies its components.  On the sample,
    # whose spins lie along `ℓ̂ = 𝐤` exactly, this item checks in four number types that
    # the components along `𝐤` are `χ₁ˡ` and `χ₂ˡ` and the others zero, exactly, and that
    # the components rebuild each vector exactly.  On the state `Tipped`, whose spins have
    # fixed components along `n̂`, `λ̂`, and `ℓ̂` and whose frame turns by `Φ` about ẑ, it
    # checks every component against its value written out with the cosine and the sine
    # of `Φ`, for several phases, to within `ϵ = 8eps(T)` of the spins, which are of order
    # one; this detects a component taken along the wrong axis or with the wrong sign.
    # It also checks each ASCII spelling, such as `chi1_x`, and that all twelve names are
    # public and none is exported.  A failure means that a state would store a component
    # under a wrong name, or that a user could not name it.
    using PostNewtonian: PostNewtonian, ascii_name, unicode_name, χ⃗₁, χ⃗₂
    using PostNewtonian: χ₁ˣ, χ₁ʸ, χ₁ᶻ, χ₂ˣ, χ₂ʸ, χ₂ᶻ
    using .TippedSpins: Tipped
    using Quaternionic: QuatVec

    for T ∈ number_types
        binary = sample(T)
        @test (χ₁ˣ(binary), χ₁ʸ(binary), χ₁ᶻ(binary)) == (0, 0, T(3//10))
        @test (χ₂ˣ(binary), χ₂ʸ(binary), χ₂ᶻ(binary)) == (0, 0, T(-1//5))
        @test QuatVec(χ₁ˣ(binary), χ₁ʸ(binary), χ₁ᶻ(binary)) == χ⃗₁(binary)
        @test QuatVec(χ₂ˣ(binary), χ₂ʸ(binary), χ₂ᶻ(binary)) == χ⃗₂(binary)
    end

    # On `Tipped`, `n̂ = cos Φ 𝐢 + sin Φ 𝐣` and `λ̂ = -sin Φ 𝐢 + cos Φ 𝐣`.
    for T ∈ number_types, phase ∈ (0, 1, 2, 4, 6, -3)
        ϵ = 8eps(T)
        binary = Binary(Tipped(T(3//5), T(2//5), T(1//4), T(phase)))
        c, s = cos(T(phase)), sin(T(phase))
        @test χ₁ˣ(binary) ≈ c / 5 + s / 10 atol = ϵ
        @test χ₁ʸ(binary) ≈ s / 5 - c / 10 atol = ϵ
        @test χ₁ᶻ(binary) ≈ T(3) / 10 atol = ϵ
        @test χ₂ˣ(binary) ≈ -3c / 10 - 2s / 5 atol = ϵ
        @test χ₂ʸ(binary) ≈ -3s / 10 + 2c / 5 atol = ϵ
        @test χ₂ᶻ(binary) ≈ -T(1) / 5 atol = ϵ
    end

    pairs = (
        :χ₁ˣ => :chi1_x,
        :χ₁ʸ => :chi1_y,
        :χ₁ᶻ => :chi1_z,
        :χ₂ˣ => :chi2_x,
        :χ₂ʸ => :chi2_y,
        :χ₂ᶻ => :chi2_z,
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
