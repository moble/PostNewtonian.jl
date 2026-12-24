@testitem "TaylorT1 stops where the binary or v̇ stops being positive" setup = [
    VocabularySamples, Allocations
] begin
    # The termination of TaylorT1 gives the validity of the binary, as `M₁`, `M₂`,
    # `χ₁deficit`, and `χ₂deficit`, and the rate `v̇` of `v` from the tangent that it is
    # given, and each must be positive while the evolution may continue.  This item checks,
    # in four number types, that all five are positive for an inspiraling binary, that `v̇`
    # is exactly the rate of `v` in the tangent, and that each turns negative where it
    # should: at a negative mass, at a spin of magnitude above 1, and where the series of
    # the flux has changed sign.  At 1PN, where the absorption is zero, the flux `ℱ` of a
    # binary of equal masses without spins changes sign near `v = 0.47`, while `ℰ′` stays
    # negative to `v = 0.8`, so `v̇ = -ℱ/ℰ′` is negative at `v = 0.6`.  A failure means that
    # an evolution would go on past the point where the binary or its inspiral stops making
    # sense, or would stop before it.  The solver checks the termination after each step, so
    # it must not allocate memory.
    using PostNewtonian: tangent, termination, v, ℱ, ℰ′

    scheme = TaylorT1(PNApproximation())
    conditions(binary, scheme) = termination(binary, tangent(binary, scheme), scheme)
    for T ∈ number_types
        binary = black_holes(T)
        inside = conditions(binary, scheme)
        @test keys(inside) === (:M₁, :M₂, :χ₁deficit, :χ₂deficit, :v̇)
        @test all(>(0), inside)
        @test inside.v̇ == tangent(binary, scheme).v
        @test termination(binary, tangent(binary, v => -one(T)), scheme).v̇ == -1

        @test conditions(black_holes(T; M₁=-1//10), scheme).M₁ < 0
        @test conditions(black_holes(T; M₂=-1//10), scheme).M₂ < 0
        # The rates of absorption aren't defined for a spin above 1, so any tangent will do.
        given(binary) = termination(binary, tangent(binary, v => one(T)), scheme)
        @test given(black_holes(T; χ₁ˡ=-101//100)).χ₁deficit < 0
        @test given(black_holes(T; χ₂ˡ=101//100)).χ₂deficit < 0

        first_order = PNApproximation(1)
        fast = black_holes(T; M₁=1//2, M₂=1//2, χ₁ˡ=0, χ₂ˡ=0, v=3//5)
        @test ℱ(fast, first_order) < 0 && ℰ′(fast, first_order) < 0
        @test conditions(fast, TaylorT1(first_order)).v̇ < 0
        @test all(>(0), values(conditions(fast, TaylorT1(first_order)))[1:4])
    end
    binary = black_holes()
    @test allocations(termination, binary, tangent(binary, scheme), scheme) == 0
end
