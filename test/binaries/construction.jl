@testitem "Keywords choose the state of a binary" begin
    # `BinaryState(; …)` chooses the state type from the names of its keywords: spins given
    # as vectors, or a rotor, make a `Quasispherical` state, and spins along `ℓ̂`, or none,
    # make a `Quasicircular` one.  `BBH(; …)` adds two black holes.  This item checks,
    # exactly, the state that each set of keywords makes, in either spelling; that the
    # frequency `Ω` gives the same binary as the `v` from which it was computed, to within
    # `ϵ = 8eps()`, since a cube root is taken; and that mixing the two kinds of spin,
    # giving both or neither of `v` and `Ω`, or leaving out a mass raises an
    # `ArgumentError`.  A failure means that the same keywords could make a binary of a
    # kind other than the one the caller described.
    using PostNewtonian: BinaryState, Quasispherical, Ω, v
    using Quaternionic: Rotor

    circular = Quasicircular(0.6, 0.4, 0.3, -0.2, 0.25, 1.0)
    @test BinaryState(; M₁=0.6, M₂=0.4, χ₁ˡ=0.3, χ₂ˡ=-0.2, v=0.25, Φ=1) === circular
    @test BinaryState(; M1=0.6, M2=0.4, chi1_ell=0.3, chi2_ell=-0.2, v=0.25, Phi=1) ===
        circular
    @test BBH(; M₁=0.6, M₂=0.4, χ₁ˡ=0.3, χ₂ˡ=-0.2, v=0.25, Φ=1) === BBH(circular)
    @test BinaryState(; M₁=0.6, M₂=0.4, v=0.25) ===
        Quasicircular(0.6, 0.4, 0.0, 0.0, 0.25, 0.0)

    spherical = Quasispherical(;
        M₁=0.6, M₂=0.4, χ⃗₁=(0.1, 0.2, 0.3), χ⃗₂=(0, 0, 0), R=1, v=0.25, Φ=0
    )
    @test BinaryState(; M₁=0.6, M₂=0.4, χ⃗₁=(0.1, 0.2, 0.3), v=0.25) === spherical
    @test BinaryState(; M1=0.6, M2=0.4, chi1=(0.1, 0.2, 0.3), v=0.25) === spherical
    @test BinaryState(; M₁=0.6, M₂=0.4, R=Rotor(1), v=0.25) isa Quasispherical{Float64}
    @test BBH(; M₁=0.6, M₂=0.4, χ⃗₂=(0, 0, 0.1), v=0.25) isa BBH{Quasispherical{Float64}}

    ϵ = 8eps()
    binary = BBH(circular)
    from_Ω = BBH(; M₁=0.6, M₂=0.4, χ₁ˡ=0.3, χ₂ˡ=-0.2, Ω=Ω(binary), Φ=1)
    @test v(from_Ω) ≈ v(binary) rtol = ϵ
    @test BBH(; M₁=0.6, M₂=0.4, Omega=Ω(binary)) isa BBH{Quasicircular{Float64}}

    @test_throws "not in both ways at once" BinaryState(;
        M₁=0.6, M₂=0.4, χ⃗₁=(0, 0, 0.3), χ₂ˡ=0.1, v=0.25
    )
    @test_throws "not in both ways at once" BinaryState(;
        M₁=0.6, M₂=0.4, R=Rotor(1), χ₁ˡ=0.1, v=0.25
    )
    @test_throws "exactly one of" BinaryState(; M₁=0.6, M₂=0.4)
    @test_throws "exactly one of" BinaryState(; M₁=0.6, M₂=0.4, v=0.25, Ω=0.01)
    @test_throws "Keyword: `M₁` or `M1`." BinaryState(; M₂=0.4, v=0.25)
end

@testitem "`BHNS` and `NSNS` from keywords store their stars" begin
    # `BHNS(; Λ₂, κ₂, λ₂, …)` and `NSNS(; Λ₁, κ₁, λ₁, Λ₂, κ₂, λ₂, …)` take the parameters
    # of their neutron stars, in either spelling, and pass the other keywords to
    # `BinaryState`.  This item checks, exactly, that each stores its stars with the state
    # that the other keywords make, and that the stars are converted to the number type of
    # the state, as the positional constructors convert them.  A failure means that a star
    # made from keywords would differ from the one made by position.
    using PostNewtonian: NeutronStar, BHNS, NSNS, Λ₁, Λ₂, κ₂, λ₂

    state = Quasicircular(0.6, 0.4, 0.3, -0.2, 0.25, 1.0)
    star = NeutronStar(400, 6, 12)
    keywords = (M₁=0.6, M₂=0.4, χ₁ˡ=0.3, χ₂ˡ=-0.2, v=0.25, Φ=1)
    @test BHNS(; Λ₂=400, κ₂=6, λ₂=12, keywords...) === BHNS(state, star)
    @test BHNS(; Lambda2=400, kappa2=6, lambda2=12, keywords...) === BHNS(state, star)
    pair = NSNS(; Λ₁=300, κ₁=5, λ₁=10, Λ₂=400, κ₂=6, λ₂=12, keywords...)
    @test pair === NSNS(state, NeutronStar(300, 5, 10), star)
    @test (Λ₁(pair), Λ₂(pair), κ₂(pair), λ₂(pair)) === (300.0, 400.0, 6.0, 12.0)

    big_star = BHNS(; Λ₂=400, κ₂=6, λ₂=12, M₁=1, M₂=1, v=big(1) / 4)
    body = big_star.parameters.body₂
    @test (body.Λ, body.κ, body.λ) == (400, 6, 12)
    @test big_star.parameters.body₂ isa NeutronStar{BigFloat}
end
