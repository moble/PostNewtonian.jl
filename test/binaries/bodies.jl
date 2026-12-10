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
