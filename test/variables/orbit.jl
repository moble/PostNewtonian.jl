@testitem "The frequency is `v³/M`, and `x` is `v²`" setup = [VocabularySamples] begin
    # In the units of the package `c = G = 1`, so `x = v²` and the frequency
    # `Ω = c³ v³ / (G M)` is `v³ / M`, half the frequency of the (2,2) mode.  This item
    # checks both in four number types to within `ϵ = 8eps(T)`, since each side is a few
    # roundings from the exact value, and checks their scaling exactly: doubling the
    # masses halves `Ω`, which is exact in binary floating point.  With dual numbers in
    # `v`, the derivative along `v` itself is twice `x` and three times `Ω`, to within
    # `ϵ`, which is Euler's theorem for their degrees in `v`.  A failure means that a
    # factor of `c`, `G`, or the total mass is missing, or that the power of `v` is wrong.
    using PostNewtonian: c, G, M, v, x, Ω
    using ForwardDiff: Dual, value, partials

    for T ∈ number_types, speed ∈ (1//10, 1//4, 2//5)
        binary = sample(T; v=speed)
        ϵ = 8eps(T)
        @test (@inferred c(binary)) isa T && c(binary) == 1
        @test (@inferred G(binary)) isa T && G(binary) == 1
        @test (@inferred x(binary)) ≈ v(binary)^2 rtol = ϵ
        @test (@inferred Ω(binary)) ≈ v(binary)^3 / M(binary) rtol = ϵ
        @test Ω(sample(T; M₁=12//10, M₂=8//10, v=speed)) == Ω(binary) / 2
    end

    ϵ = 8eps()
    for speed ∈ (0.1, 0.25, 0.4)
        numbers = (Dual.((0.6, 0.4, 0.3, -0.2), 0.0)..., Dual(speed, speed), Dual(1.0, 0.0))
        binary = Binary(Quasicircular(numbers...))
        @test partials(x(binary))[1] ≈ 2value(x(binary)) rtol = ϵ
        @test partials(Ω(binary))[1] ≈ 3value(Ω(binary)) rtol = ϵ
    end
end

@testitem "Each variable of the orbit counts its power of 1/c" begin
    # Inside an expansion, the PN order of a term is the sum of the powers of `1/c` that
    # its quantities stand for, as declared for each with `c⁻¹exponent`.  `c` itself has
    # the power −1, `v` stands for `v/c`, `x` for `x/c²`, the PN parameter `γₚₙ` for
    # `G M / (r c²)`, and the separation `r` for `r c²`.  The Newtonian angular momentum
    # `L⃗_N` stands for `c L⃗_N`: with `G = c = 1`, its leading value is `μ M / v`, and `v`
    # stands for `v/c`.  The answers are exact integers.  A wrong power would put every term
    # that contains the quantity at the wrong PN order, silently.  Each check guards a
    # declaration against change, and can't show that the declared power is right.
    using PostNewtonian: c, v, x, γₚₙ, r, L⃗_N, c⁻¹exponent

    @test c⁻¹exponent(c) === -1
    @test c⁻¹exponent(v) === 1
    @test c⁻¹exponent(x) === 2
    @test c⁻¹exponent(γₚₙ) === 2
    @test c⁻¹exponent(r) === -2
    @test c⁻¹exponent(L⃗_N) === -1
end

@testitem "`γₚₙ`, `r`, and `L⃗_N` are errors unless they are replaced" setup = [
    VocabularySamples
] begin
    # The PN parameter `γₚₙ` and the separation `r` come from a series that is not
    # written yet, and the Newtonian angular momentum `L⃗_N` is computed from `r`.  A
    # quantity that is not written has to raise an error, never return a made-up value, and
    # the approximation can give it a value in its place.  This item calls each one without
    # a replacement and reads the error, and then with one.  The gauge constant `r₀′` does
    # not have a formula, and it takes the package's default, the total mass `M`, unless it
    # is replaced.  The values are compared exactly.
    using PostNewtonian: γₚₙ, r, r₀′, L⃗_N, M, MissingVariable

    binary = sample()
    approximation = PNApproximation()
    @test_throws MissingVariable γₚₙ(binary, approximation)
    @test_throws MissingVariable r(binary, approximation)
    @test r₀′(binary, approximation) === M(binary)
    @test_throws MissingVariable L⃗_N(binary, approximation)

    @test γₚₙ(binary, PNApproximation((;), γₚₙ => 1//10)) === 0.1
    @test r(binary, PNApproximation((;), r => 10)) === 10.0
    @test r₀′(binary, PNApproximation((;), r₀′ => 2)) === 2.0
end

@testitem "`L⃗_N` is the Newtonian angular momentum" setup = [VocabularySamples] begin
    # The Newtonian orbital angular momentum `L⃗_N = μ r² Ω ℓ̂` is computed from the
    # separation `r`, which this item replaces.  With the Newtonian separation `M / v²`,
    # Kepler's law, it must be `μ M / v` along `ℓ̂`, the form in which the old package wrote
    # it; with `r = 10`, it must be `100 μ Ω ℓ̂`.  Both are compared as vectors in four
    # number types for two values of `v`, to within `ϵ = 8eps(T)` of their length, because
    # each is a product of a few rounded numbers, while a wrong power of `r` or of `Ω`
    # would be wrong by a factor of `v` or of 10.
    using PostNewtonian: L⃗_N, M, μ, v, Ω, r, ℓ̂

    for T ∈ number_types, speed ∈ (1//4, 1//2)
        binary = sample(T; v=speed)
        ϵ = 8eps(T)
        kepler = PNApproximation((;), r => M(binary) / v(binary)^2)
        @test isapprox(
            L⃗_N(binary, kepler), μ(binary) * M(binary) / v(binary) * ℓ̂(binary); rtol=ϵ
        )
        ten = PNApproximation((;), r => 10)
        @test isapprox(L⃗_N(binary, ten), 100μ(binary) * Ω(binary) * ℓ̂(binary); rtol=ϵ)
    end
end

@testitem "The spins stand one power of 1/c after `L⃗_N` in the total angular momentum" setup = [
    VocabularySamples
] begin
    # The total angular momentum of a binary is `L⃗_N + S⃗` at leading order.  In the papers
    # its second term stands one power of `1/c` after its first, as in the `L⃗ + S⃗/c` of Bohé
    # et al. (2012), whose spins are `c` times those of the vocabulary.  Inside an expansion,
    # `L⃗_N` is counted by its declared power, and a spin, which doesn't declare one, as a
    # plain number.  This item expands the sum, multiplied by `v` so that the series starts
    # at the power 0, and checks that its coefficients at the powers 0 and 1 are `v L⃗_N` and
    # `v S⃗`, exactly.  A failure means that a formula that adds a spin to the orbital
    # angular momentum would have one of the two at the wrong PN order, silently.
    using PostNewtonian: @formulas, expansion, L⃗_N, S⃗, M, v, r

    @formulas module Total
    import PostNewtonian: L⃗_N, S⃗, v
    iscompatible(binary, approximation) = true
    @pn_expression vJ⃗ = @pn_expansion(v * L⃗_N + v * S⃗)
    end

    for T ∈ number_types
        binary = sample(T)
        kepler = PNApproximation((;), r => M(binary) / v(binary)^2)
        coefficients = expansion(Total.vJ⃗, binary, kepler).coefficients
        @test coefficients[1] == v(binary) * L⃗_N(binary, kepler)
        @test coefficients[2] == v(binary) * S⃗(binary)
    end
end

@testitem "The frame is orthonormal, right-handed, and turns with `Φ`" setup = [
    VocabularySamples
] begin
    # The frame of the binary is `n̂`, `λ̂`, and `ℓ̂`, the images of x̂, ŷ, and ẑ under the
    # rotor `R`.  For a `Quasicircular` binary `R` turns the frame about ẑ by the phase
    # `Φ`, so `n̂ = (cos Φ, sin Φ, 0)`, `λ̂ = (-sin Φ, cos Φ, 0)`, and `ℓ̂ = ẑ`.  This item
    # checks those components, the products that make the frame orthonormal and
    # right-handed, for phases in each quadrant in four number types.  Each component is
    # within three roundings of its exact value, so the tolerance is the absolute
    # `ϵ = 8eps(T)` of a unit vector.  With a dual number in `Φ`, the derivatives are
    # `∂n̂/∂Φ = λ̂`, `∂λ̂/∂Φ = -n̂`, and `∂ℓ̂/∂Φ = 0`: the frame turns counterclockwise about
    # `ℓ̂` as `Φ` grows, and `Ω > 0`, so `ℓ̂` is along the orbital angular velocity.  A
    # failure means that the frame turns the wrong way, or that `n̂` is not at the angle
    # `Φ`.
    using PostNewtonian: Φ, Ω, n̂, λ̂, ℓ̂, numbertype
    using LinearAlgebra: ⋅, ×
    using ForwardDiff: Dual, value, partials

    components(a) = (a.x, a.y, a.z)
    for T ∈ number_types, phase ∈ (0, 1, 2, 4, 6, -3)
        binary = sample(T; Φ=phase)
        n, λ, ℓ = n̂(binary), λ̂(binary), ℓ̂(binary)
        s, c = sincos(Φ(binary))
        ϵ = 8eps(T)
        for (a, expected) ∈ ((n, (c, s, 0)), (λ, (-s, c, 0)), (ℓ, (0, 0, 1)))
            @test all(isapprox.(components(a), expected; atol=ϵ))
            @test numbertype(a) === T
        end
        @test n ⋅ n ≈ 1 rtol = ϵ
        @test λ ⋅ λ ≈ 1 rtol = ϵ
        @test ℓ ⋅ ℓ ≈ 1 rtol = ϵ
        @test abs(n ⋅ λ) ≤ ϵ && abs(λ ⋅ ℓ) ≤ ϵ && abs(ℓ ⋅ n) ≤ ϵ
        @test all(isapprox.(components(n × λ), components(ℓ); atol=ϵ))
        @test all(isapprox.(components(λ × ℓ), components(n); atol=ϵ))
        @test all(isapprox.(components(ℓ × n), components(λ); atol=ϵ))
        @inferred n̂(binary)
    end

    ϵ = 8eps()
    for phase ∈ (0.0, 1.0, 2.0, 4.0, 6.0, -3.0)
        numbers = (Dual.((0.6, 0.4, 0.3, -0.2, 0.25), 0.0)..., Dual(phase, 1.0))
        binary = Binary(Quasicircular(numbers...))
        n, λ, ℓ = components.((n̂(binary), λ̂(binary), ℓ̂(binary)))
        derivative(a) = map(component -> partials(component)[1], a)
        @test all(isapprox.(derivative(n), value.(λ); atol=ϵ))
        @test all(isapprox.(derivative(λ), .-value.(n); atol=ϵ))
        @test all(isapprox.(derivative(ℓ), 0; atol=ϵ))
        @test value(Ω(binary)) > 0
    end
end

@testitem "Each variable of the orbit has a public ASCII name" begin
    # A caller who cannot type `Φ` writes `Phi`.  Both spellings of every name of the
    # vocabulary are public, and neither is exported.  This item checks each pair of names
    # of the orbital variables: that both are the same quantity, that each spelling is
    # found from the other, and that both are public but not exported.  `c`, `G`, `v`,
    # `x`, and `R` are their own ASCII spellings.  A failure means that a keyword or an
    # import would reach the wrong quantity, or that a name is missing from the public
    # names or is exported.
    using PostNewtonian: PostNewtonian, ascii_name, unicode_name

    pairs = (
        :Φ => :Phi,
        :Ω => :Omega,
        :n̂ => :n_hat,
        :λ̂ => :lambda_hat,
        :ℓ̂ => :ell_hat,
        :γₚₙ => :inverse_separation,
        :r => :separation,
        :r₀′ => :r0prime,
        :L⃗_N => :L_N,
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
    for name ∈ (:c, :G, :v, :x, :R)
        @test ascii_name(name) === name
        @test Base.ispublic(PostNewtonian, name)
        @test !Base.isexported(PostNewtonian, name)
    end
end

@testitem "The rotor's stored components are those of `R`" setup = [VocabularySamples] begin
    # A state whose frame precesses stores the components `Rʷ`, `Rˣ`, `Rʸ`, and `Rᶻ` of
    # the rotor `R = Rʷ + Rˣ 𝐢 + Rʸ 𝐣 + Rᶻ 𝐤`.  Each has a formula, so every binary that
    # supplies the rotor supplies its components.  On the sample, whose rotor is
    # `exp(Φ 𝐤 / 2)`, this item checks in four number types and for several phases that
    # `Rˣ` and `Rʸ` are exactly zero, and that `Rʷ` and `Rᶻ` are the cosine and the sine
    # of `Φ/2` and rebuild the rotor, to within `ϵ = 8eps(T)`, since `Rotor` normalizes
    # what it is given.  On the toy state `Turned`, whose rotor `exp(Φ 𝐢 / 2) exp(Φ 𝐣 / 3)`
    # has four components that differ, it checks each against its value written out with
    # cosines and sines, to within `ϵ`, which detects a component read from the wrong
    # place or with the wrong sign.  It also checks each ASCII spelling, such as `R_w`,
    # and that all eight names are public and none is exported.  A failure means that a
    # state would store a component under a wrong name or in a wrong place, or that a user
    # could not name it.
    using PostNewtonian: PostNewtonian, ascii_name, unicode_name, R, Rʷ, Rˣ, Rʸ, Rᶻ
    using PostNewtonian: @formulas, BinaryState
    using Quaternionic: Rotor

    struct Turned{T} <: BinaryState{4,T}
        M₁::T
        M₂::T
        v::T
        Φ::T
    end

    @formulas module TurnedVariables
    import PostNewtonian: R, Φ
    import Quaternionic: 𝐢, 𝐣
    import ..Turned
    iscompatible(binary, approximation) = true
    @variable R(binary::Binary{<:Turned}) = exp(Φ / 2 * 𝐢) * exp(Φ / 3 * 𝐣)
    end

    for T ∈ number_types, Φ ∈ (0, 1, 2, 4, 6, -3)
        ϵ = 8eps(T)
        binary = sample(T; Φ)
        @test Rˣ(binary) == 0 && Rʸ(binary) == 0
        @test Rotor(Rʷ(binary), Rˣ(binary), Rʸ(binary), Rᶻ(binary)) ≈ R(binary) rtol = ϵ
        @test Rʷ(binary) ≈ cos(T(Φ) / 2) rtol = ϵ
        @test Rᶻ(binary) ≈ sin(T(Φ) / 2) atol = ϵ

        turned = Binary(Turned(T(3//5), T(2//5), T(1//4), T(Φ)))
        a, b = T(Φ) / 2, T(Φ) / 3
        @test Rʷ(turned) ≈ cos(a) * cos(b) atol = ϵ
        @test Rˣ(turned) ≈ sin(a) * cos(b) atol = ϵ
        @test Rʸ(turned) ≈ cos(a) * sin(b) atol = ϵ
        @test Rᶻ(turned) ≈ sin(a) * sin(b) atol = ϵ
    end

    pairs = (:Rʷ => :R_w, :Rˣ => :R_x, :Rʸ => :R_y, :Rᶻ => :R_z)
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
