@testitem "γₚₙ solves the series of Bohé et al. at its own separation" setup = [
    VocabularySamples
] begin
    # The 3PN term of the series `Γ` of Eq. (4.3) of Bohé et al. (2012) holds the
    # separation `r`, so `γₚₙ` is the value of `Γ` at the separation that `γₚₙ` itself
    # gives, `r = G M / (γₚₙ c²)`, and the package finds it by iteration.  So at every
    # order through 6PN, in `Float64` and `BigFloat`, `Γ` evaluated with `r` replaced by
    # the package's `r` must return `γₚₙ` to within a few roundings, `ϵ = 8eps(T)`.  Below
    # 3PN the series doesn't hold `r`, and the two are equal.  A failure means that the
    # iteration stopped before it converged, or that `r` and `γₚₙ` disagree.
    using PostNewtonian: γₚₙ, r
    using PostNewtonian.PNExpressions: Γ
    for T ∈ (Float64, BigFloat), order ∈ 0:(1 // 2):6
        ϵ = 8eps(T)
        binary = black_holes(T)
        approximation = PNApproximation(order)
        separation = r(binary, approximation)
        value = Γ(binary, PNApproximation(order, r => separation))
        @test value ≈ γₚₙ(binary, approximation) rtol = ϵ
    end
end

@testitem "A replaced separation is used as given" setup = [VocabularySamples] begin
    # An approximation can replace `r` by a value, as for a comparison with a code that
    # uses the Newtonian separation.  Then `r` must be that value, and `γₚₙ` must be the
    # series `Γ` at that separation, which every step of the iteration returns, even where
    # `G M / (r c²)` differs from it.  A failure means that the formula of `γₚₙ` overwrote
    # the replacement.
    using PostNewtonian: γₚₙ, r
    using PostNewtonian.PNExpressions: Γ
    binary = black_holes()
    for order ∈ 0:(1 // 2):6
        approximation = PNApproximation(order, r => 10)
        @test r(binary, approximation) == 10
        @test γₚₙ(binary, approximation) == Γ(binary, approximation)
    end
end

@testitem "γₚₙ′ is the slope of γₚₙ, and r′ follows by the chain rule" setup = [
    VocabularySamples
] begin
    # Both derivatives with respect to `v` are taken with dual numbers through the
    # iteration that finds `γₚₙ`.  At every order through 6PN, `γₚₙ′` is compared with the
    # slope of `γₚₙ` between `v - δ` and `v + δ`, computed in `BigFloat` with `δ = 1e-25`,
    # which differs from the derivative by about `δ²`, so the two must agree to within
    # `ϵ = 8eps()` in `Float64` and to within `1e-45` in `BigFloat`.  The separation is
    # `r = G M / (γₚₙ c²)`, so its derivative must be `r′ = -(r / γₚₙ) γₚₙ′`, to within
    # `8eps(T)`.  A failure means that the dual numbers lost the derivative, or a part of
    # it, somewhere in the iteration.
    using PostNewtonian: γₚₙ, r, γₚₙ′, r′
    δ = big(10)^-25
    for T ∈ (Float64, BigFloat), order ∈ 0:(1 // 2):6
        binary = black_holes(T)
        approximation = PNApproximation(order)
        above, below = (
            γₚₙ(black_holes(BigFloat; v), approximation) for v ∈ (1//4 + δ, 1//4 - δ)
        )
        slope = (above - below) / 2δ
        derivative = γₚₙ′(binary, approximation)
        @test derivative ≈ slope rtol = max(8eps(T), 1e-45)

        expected = -r(binary, approximation) / γₚₙ(binary, approximation) * derivative
        @test r′(binary, approximation) ≈ expected rtol = 8eps(T)
    end
end
