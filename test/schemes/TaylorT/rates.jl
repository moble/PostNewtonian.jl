@testitem "v̇ₜ₁ is -(ℱ + Ṁ₁ + Ṁ₂)/ℰ′ on any quasicircular orbit" setup = [
    VocabularySamples, NonspinningStates
] begin
    # `v̇ₜ₁` is the rate of `v` under TaylorT1, `-(ℱ + Ṁ₁ + Ṁ₂)/ℰ′`, in which the flux `ℱ`,
    # the rates `Ṁ₁` and `Ṁ₂` at which the horizons absorb energy, and `ℰ′`, the derivative
    # of the binding energy by `v`, are each evaluated under the approximation, and then
    # combined.  Its domain is every binary on a noneccentric orbit, and that of the rates
    # of absorption every binary of two black holes.  This item compares it with that ratio
    # on binary black holes with aligned spins and without spins, whose series have
    # different complete orders, under orders given as a number and by name, and with
    # incomplete orders truncated, in four number types.  Both sides combine the same four
    # values, so they agree to within `ϵ = 8eps(T)`.  A failure means that the rate is not
    # computed from the values of the series under the approximation that the caller gave.
    using PostNewtonian: ℱ, ℰ′, Ṁ₁, Ṁ₂, TruncateIncomplete, v̇ₜ₁
    using .NonspinningStates: nonspinning

    approximations = (
        PNApproximation(0),
        PNApproximation(5//2),
        PNApproximation((default=7//2, waveform=1)),
        PNApproximation(4; incomplete=TruncateIncomplete()),
        PNApproximation(),
    )
    for T ∈ number_types, approximation ∈ approximations
        ϵ = 8eps(T)
        for binary ∈ (black_holes(T), nonspinning(T))
            absorbed = Ṁ₁(binary, approximation) + Ṁ₂(binary, approximation)
            ratio = -(ℱ(binary, approximation) + absorbed) / ℰ′(binary, approximation)
            @test v̇ₜ₁(binary, approximation) ≈ ratio rtol = ϵ
            @test v̇ₜ₁(binary, approximation) isa T
        end
    end
end

@testitem "v̇ₜ₁ and TaylorT1_v_dot are one public quantity" begin
    # A caller who cannot type `v̇ₜ₁` writes `TaylorT1_v_dot`, after the name `TaylorT1_v̇`
    # of the present package.  This item checks that the two names are one quantity, that
    # each spelling is found from the other, and that both are public but not exported.  A
    # failure means that a name is missing from the public names, is exported, or reaches
    # a different quantity.
    using PostNewtonian: PostNewtonian, ascii_name, unicode_name, TaylorT1_v_dot, v̇ₜ₁

    @test TaylorT1_v_dot === v̇ₜ₁
    @test ascii_name(:v̇ₜ₁) === :TaylorT1_v_dot
    @test unicode_name(:TaylorT1_v_dot) === :v̇ₜ₁
    for name ∈ (:v̇ₜ₁, :TaylorT1_v_dot)
        @test Base.ispublic(PostNewtonian, name)
        @test !Base.isexported(PostNewtonian, name)
    end
end
