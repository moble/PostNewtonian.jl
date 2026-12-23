@testitem "`BBH(state)` stores the state and two black holes" setup = [Allocations] begin
    # A black hole is described entirely by its mass and its spin, which the state
    # stores, so `BlackHole` is a body without fields, and the parameters of a binary of
    # two black holes are `Bodies(BlackHole(), BlackHole())`.  `BBH{S}` is the type of
    # such a binary with a state of the type `S`, and `BBH(state)` makes one.  This item
    # checks what each stores and its type, that the binary is stored inline, so that a
    # vector of them is one block of memory, and that making one does not allocate.  The
    # comparisons are exact.  A failure means that a binary of black holes is not the
    # `Binary` for which every formula is written, or that it costs memory to make.
    using PostNewtonian: BlackHole, Bodies

    state = Quasicircular(0.6, 0.4, 0.3, -0.2, 0.25, 1.0)
    binary = BBH(state)
    @test fieldcount(BlackHole) == 0
    @test Bodies(BlackHole(), BlackHole()) isa Bodies{BlackHole,BlackHole}
    @test fieldnames(Bodies) == (:body₁, :body₂)
    @test BBH{Quasicircular{Float64}} ===
        Binary{Quasicircular{Float64},Bodies{BlackHole,BlackHole}}
    @test binary === Binary(state, Bodies(BlackHole(), BlackHole()))
    @test binary isa BBH{Quasicircular{Float64}}
    @test binary.state === state
    @test binary.parameters.body₁ === binary.parameters.body₂ === BlackHole()
    @test isbits(binary)
    @test allocations(BBH, state) == 0
    @test BBH(map(big, state)) isa BBH{Quasicircular{BigFloat}}
    @test Base.isexported(PostNewtonian, :BBH)
    @test Base.ispublic(PostNewtonian, :BlackHole) && Base.ispublic(PostNewtonian, :Bodies)
end

@testitem "The bodies do not change the values of a state" setup = [VocabularySamples] begin
    # The parameters of a binary of two black holes do not store any number, so a
    # quantity of the vocabulary has the same value on `BBH(state)` as on the binary of
    # the state alone, in every number type, as this item checks for fourteen of them.
    # The values are computed by the same arithmetic, so the comparisons are exact.  A
    # failure means that a formula reads the parameters where it should read the state,
    # or that a method of a variable for a state does not apply to a binary of black
    # holes.
    using PostNewtonian: M, ν, δ, v, x, Ω, Φ, n̂, ℓ̂, χ⃗₁, χ⃗₂, S⃗, Σ⃗
    using PostNewtonian.PNVariables: Sˡ

    for T ∈ number_types
        alone = sample(T)
        black_holes = BBH(alone.state)
        for q ∈ (M, ν, δ, v, x, Ω, Φ, n̂, ℓ̂, χ⃗₁, χ⃗₂, S⃗, Σ⃗, Sˡ)
            @test q(black_holes) == q(alone)
        end
    end
end

@testitem "`BHNS` and `NSNS` promote their states and stars" setup = [Allocations] begin
    # A `NeutronStar` stores its tidal deformability `Λ` and the constants `κ` and `λ` of
    # the quadrupole and the octupole that its spin induces.  `BHNS(state, star)` makes a
    # binary of a black hole, body 1, and the star, body 2, and `NSNS(state, star₁,
    # star₂)` one of two stars, and both convert the state and the stars to the promotion
    # of their number types, so that the number type of the binary describes every number
    # in it.  This item checks, exactly, what each stores and its type, the promotion in
    # both directions, that the binary is `isbits`, that making one does not allocate, and
    # that the keyword constructor of a star accepts either spelling and requires all
    # three.  A failure means that a parameter of a star would keep a number type of its
    # own, so that a formula would be evaluated in the wrong one.
    using PostNewtonian: NeutronStar, BHNS, NSNS, BlackHole, Bodies, numbertype

    state = Quasicircular(0.6, 0.4, 0.3, -0.2, 0.25, 1.0)
    star = NeutronStar(400, 6, 12)
    @test star === NeutronStar{Int}(400, 6, 12)
    @test NeutronStar(400, 6.0, 12) === NeutronStar(400.0, 6.0, 12.0)
    @test NeutronStar(; Λ=400, κ=6, λ=12) === star
    @test NeutronStar(; Lambda=400, kappa=6, lambda=12) === star
    @test_throws ArgumentError NeutronStar(; Λ=400, κ=6)
    @test_throws ArgumentError NeutronStar(; Λ=400, Lambda=400, κ=6, λ=12)

    binary = BHNS(state, star)
    @test binary === Binary(state, Bodies(BlackHole(), NeutronStar(400.0, 6.0, 12.0)))
    @test binary isa BHNS{Quasicircular{Float64}}
    @test !(binary isa BBH) && !(binary isa NSNS)
    @test isbits(binary)
    @test allocations(BHNS, state, star) == 0

    big_state = BHNS(map(big, state), star)
    @test numbertype(big_state) === BigFloat
    @test big_state.parameters.body₂ isa NeutronStar{BigFloat}
    big_star = BHNS(state, NeutronStar(big(400), 6, 12))
    @test big_star.state isa Quasicircular{BigFloat}
    @test big_star.state == map(big, state)

    other = NeutronStar(300.0f0, 5.0f0, 10.0f0)
    pair = NSNS(state, star, other)
    @test pair === Binary(
        state, Bodies(NeutronStar(400.0, 6.0, 12.0), NeutronStar(300.0, 5.0, 10.0))
    )
    @test pair isa NSNS{Quasicircular{Float64}}
    @test !(pair isa BHNS) && !(pair isa BBH)
    @test NSNS(map(Float32, state), other, other).state isa Quasicircular{Float32}
    @test all(name -> Base.ispublic(PostNewtonian, name), (:NeutronStar, :BHNS, :NSNS))
end

@testitem "`map` applies `f` to the numbers that the bodies store" begin
    # `map(f, binary)` applies `f` to the numbers of the state and to those of each body:
    # a neutron star stores `Λ`, `κ`, and `λ`, and a black hole doesn't store any number.
    # This item checks, for a `BBH`, a `BHNS`, and an `NSNS`, that `map(big, binary)` is a
    # binary of the same kind whose state and stars are in `BigFloat`, with the same values
    # exactly, and that a black hole is unchanged.  The values are exact in both number
    # types, so the comparisons are exact.  A failure means that a star would keep the
    # number type of the binary from before the change, so that a formula would mix the
    # two.
    using PostNewtonian: NeutronStar, BHNS, NSNS, BlackHole, numbertype

    state = Quasicircular(0.6, 0.4, 0.3, -0.2, 0.25, 1.0)
    star₁ = NeutronStar(300.0, 5.5, 10.5)
    star₂ = NeutronStar(400.0, 6.25, 12.5)
    binaries = (
        BBH(state) => BBH{Quasicircular{BigFloat}},
        BHNS(state, star₂) => BHNS{Quasicircular{BigFloat}},
        NSNS(state, star₁, star₂) => NSNS{Quasicircular{BigFloat}},
    )
    for (binary, B) ∈ binaries
        @test map(big, binary) isa B
        @test numbertype(map(big, binary)) === BigFloat
        @test map(big, binary).state == map(big, state)
    end

    @test map(big, BBH(state)).parameters === BBH(state).parameters
    @test map(big, BHNS(state, star₂)).parameters.body₁ === BlackHole()
    stars = map(big, NSNS(state, star₁, star₂)).parameters
    @test stars.body₁ isa NeutronStar{BigFloat} && stars.body₂ isa NeutronStar{BigFloat}
    @test (stars.body₁.Λ, stars.body₁.κ, stars.body₁.λ) == (300, 5.5, 10.5)
    @test (stars.body₂.Λ, stars.body₂.κ, stars.body₂.λ) == (400, 6.25, 12.5)
end

@testitem "The parameters of the bodies are read from the kind of each body" begin
    # The tidal deformabilities `Λ₁` and `Λ₂` and the constants `κ₁`, `κ₂`, `λ₁`, and `λ₂`
    # are read from the bodies: a black hole has `Λ = 0` and `κ = λ = 1`, and a neutron
    # star has the values that it stores.  This item checks all six, exactly, on a `BBH`,
    # a `BHNS`, and an `NSNS` with stars whose values differ, in `Float64` and in
    # `BigFloat`, and that each value has the number type of the binary and is inferred.
    # On a binary made from the state alone, which doesn't store its bodies, each must
    # raise `MissingVariable` under an approximation that doesn't replace it, rather than
    # return the values of a black hole.  A failure means that a formula would read a
    # parameter of the wrong body, or of a body that the binary doesn't have.
    using PostNewtonian: NeutronStar, BHNS, NSNS, MissingVariable
    using PostNewtonian: Λ₁, Λ₂, κ₁, κ₂, λ₁, λ₂
    using Test: @inferred

    parameters = (Λ₁, Λ₂, κ₁, κ₂, λ₁, λ₂)
    for T ∈ (Float64, BigFloat)
        state = Quasicircular(T.((0.6, 0.4, 0.3, -0.2, 0.25, 1.0))...)
        expected = (
            BBH(state) => (0, 0, 1, 1, 1, 1),
            BHNS(state, NeutronStar(400, 6, 12)) => (0, 400, 1, 6, 1, 12),
            NSNS(state, NeutronStar(300, 5, 10), NeutronStar(700, 9, 20)) =>
                (300, 700, 5, 9, 10, 20),
        )
        for (binary, values) ∈ expected, (q, value) ∈ zip(parameters, values)
            @test (@inferred q(binary)) isa T
            @test q(binary) == value
        end
        for q ∈ parameters
            @test_throws MissingVariable q(Binary(state), PNApproximation())
        end
    end
end

@testitem "`isbinaryblackhole` is known from the type of the binary" begin
    # `body_trait` gives the kinds of the two bodies as `Tuple{B₁,B₂}`, from the type of
    # the parameters, and `Tuple{Any,Any}` for a binary that doesn't store its bodies.
    # `isbinaryblackhole` is true only when both are black holes.  This item checks both,
    # exactly, for each kind of binary, and that each value is a constant when the code is
    # compiled, so that a domain written with `isbinaryblackhole` compiles away.  A failure
    # means that a formula for two black holes would be applied to a neutron star, or
    # refused for two black holes, or that its domain would be checked at run time.
    using PostNewtonian: NeutronStar, BHNS, NSNS, BlackHole, body_trait, isbinaryblackhole
    using PostNewtonian: isconstant

    state = Quasicircular(0.6, 0.4, 0.3, -0.2, 0.25, 1.0)
    star = NeutronStar(400.0, 6.0, 12.0)
    kinds = (
        BBH(state) => (Tuple{BlackHole,BlackHole}, true),
        BHNS(state, star) => (Tuple{BlackHole,NeutronStar{Float64}}, false),
        NSNS(state, star, star) =>
            (Tuple{NeutronStar{Float64},NeutronStar{Float64}}, false),
        Binary(state) => (Tuple{Any,Any}, false),
    )
    for (binary, (trait, both)) ∈ kinds
        @test body_trait(binary) === body_trait(typeof(binary)) === trait
        @test isbinaryblackhole(binary) === both
        @test isconstant(body_trait, typeof(binary))
        @test isconstant(isbinaryblackhole, typeof(binary))
    end
    @test Base.ispublic(PostNewtonian, :isbinaryblackhole)
    @test Base.ispublic(PostNewtonian, :body_trait)
end
