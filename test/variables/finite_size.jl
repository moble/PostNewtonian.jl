@testitem "The parameters of the bodies are errors unless they are given" setup = [
    VocabularySamples
] begin
    # The tidal deformabilities `Λ₁` and `Λ₂` and the constants `κ₁`, `κ₂`, `λ₁`, and `λ₂`
    # of the quadrupoles and octupoles that the spins induce are declared without a
    # formula, so on a binary without bodies, such as the sample, each must raise an error
    # rather than return a made-up value, such as that of a black hole.  Called without an
    # approximation, as any variable without a formula, each raises `MissingApproximation`.
    # The approximation can give each a value in its place, which must come back exactly,
    # in the number type of the binary.
    using PostNewtonian: Λ₁, Λ₂, κ₁, κ₂, λ₁, λ₂, MissingVariable, MissingApproximation

    binary = sample()
    for q ∈ (Λ₁, Λ₂, κ₁, κ₂, λ₁, λ₂)
        @test_throws MissingApproximation q(binary)
        @test_throws MissingVariable q(binary, PNApproximation())
        @test q(binary, PNApproximation((;), q => 300)) === 300.0
    end
end

@testitem "`Λ̃` is the common deformability when the bodies are alike" setup = [
    VocabularySamples
] begin
    # The combined tidal deformability `Λ̃` of the LVK is defined so that it equals the
    # deformability of each body when the masses are equal and `Λ₁ = Λ₂`.  This item
    # checks that for several values in four number types, to within `ϵ = 8eps(T)`, while
    # a wrong coefficient, such as a factor other than 16/13, would be wrong by a fraction
    # of order one.  With both deformabilities zero, as for two black holes, `Λ̃` is
    # exactly zero.
    using PostNewtonian: Λ₁, Λ₂, Λ̃

    for T ∈ number_types, m ∈ (1//2, 3//10, 7//3)
        binary = sample(T; M₁=m, M₂=m)
        ϵ = 8eps(T)
        for Λ ∈ (1, 400, 1234//8)
            alike = PNApproximation((;), Λ₁ => T(Λ), Λ₂ => T(Λ))
            @test Λ̃(binary, alike) ≈ Λ rtol = ϵ
        end
        @test Λ̃(binary, PNApproximation((;), Λ₁ => T(0), Λ₂ => T(0))) == 0
    end
end

@testitem "`Λ̃` doesn't depend on the labels of the bodies" setup = [VocabularySamples] begin
    # The labels of the bodies are not ordered, so `Λ̃` must be the same when the masses
    # and the deformabilities are exchanged.  Its formula exchanges the two terms of its
    # sum exactly, and addition commutes in floating point, so the comparison is exact.  A
    # failure means that `Λ̃` treats the two bodies differently, as a form written for
    # `M₁ ≥ M₂` with `√(1 - 4ν)` in place of the signed `δ` would.
    using PostNewtonian: Λ₁, Λ₂, Λ̃

    masses = ((6//10, 4//10), (1//2, 1//2), (7//3, 2//3), (1//3, 1//5))
    for T ∈ number_types, (m₁, m₂) ∈ masses, (a, b) ∈ ((300, 0), (400, 700))
        binary = sample(T; M₁=m₁, M₂=m₂)
        exchanged = sample(T; M₁=m₂, M₂=m₁)
        given = PNApproximation((;), Λ₁ => T(a), Λ₂ => T(b))
        given_exchanged = PNApproximation((;), Λ₁ => T(b), Λ₂ => T(a))
        @test Λ̃(exchanged, given_exchanged) == Λ̃(binary, given)
    end
end

@testitem "`Λ̃` is Wade et al.'s form in `ν` and `δ`" setup = [VocabularySamples] begin
    # Eqs. (5) and (6) of Wade et al. (2014) write the combined tidal deformability as
    # `Λ̃ = (8/13) [(1 + 7ν - 31ν²)(Λ₁ + Λ₂) + δ (1 + 9ν - 11ν²)(Λ₁ - Λ₂)]`, with the
    # reduced mass ratio `ν` and the signed mass difference ratio `δ`, while the package
    # uses the LVK's form in the masses.  This item evaluates Wade's form exactly, in
    # rationals, from the same inputs, and compares `Λ̃` with it in four number types for
    # masses in both orders and pairs of deformabilities that include a zero.  The worst
    # error of `Λ̃` was 2.4 `eps(T)`, so `ϵ = 8eps(T)` holds with room, while a failure
    # means that `Λ̃` is not the combination of Wade et al.  Wade's form itself, evaluated
    # in floating point, loses up to 17 `eps(T)` to cancellation, so it would not serve as
    # the comparison.
    using PostNewtonian: Λ₁, Λ₂, Λ̃

    function wade(m₁, m₂, a, b)
        m₁, m₂, a, b = Rational{BigInt}.((m₁, m₂, a, b))
        M = m₁ + m₂
        ν = m₁ * m₂ / M^2
        δ = (m₁ - m₂) / M
        return 8//13 * ((1 + 7ν - 31ν^2) * (a + b) + δ * (1 + 9ν - 11ν^2) * (a - b))
    end

    masses = ((6//10, 4//10), (4//10, 6//10), (1//2, 1//2), (7//3, 2//3), (2//3, 7//3))
    deformabilities = ((300, 0), (0, 500), (400, 400), (123//4, 789//8), (1000, 3))
    for T ∈ number_types, (m₁, m₂) ∈ masses, (a, b) ∈ deformabilities
        binary = sample(T; M₁=m₁, M₂=m₂)
        given = PNApproximation((;), Λ₁ => T(a), Λ₂ => T(b))
        @test Λ̃(binary, given) ≈ wade(m₁, m₂, a, b) rtol = 8eps(T)
    end
end

@testitem "Each parameter of the bodies has a public ASCII name" begin
    # A caller who cannot type `Λ₁` writes `Lambda1`.  Both spellings of every name of the
    # vocabulary are public, and neither is exported.  This item checks each pair of names
    # of the parameters of the bodies: that both are the same quantity, that each spelling
    # is found from the other, and that both are public but not exported.  A failure means
    # that a keyword or an import would reach the wrong quantity, or that a name is missing
    # from the public names or is exported.
    using PostNewtonian: PostNewtonian, ascii_name, unicode_name

    pairs = (
        :Λ₁ => :Lambda1,
        :Λ₂ => :Lambda2,
        :κ₁ => :kappa1,
        :κ₂ => :kappa2,
        :λ₁ => :lambda1,
        :λ₂ => :lambda2,
        :Λ̃ => :Lambda_tilde,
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
