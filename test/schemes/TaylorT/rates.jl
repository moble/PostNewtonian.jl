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

@testitem "v̇ₜ₄ and v̇ₜ₅ are a truncated ratio and the reciprocal of one" setup = [
    VocabularySamples, NonspinningStates, Allocations
] begin
    # The balance of energy gives the rate of `v` as `N/D`, where `N = ℱ + Ṁ₁ + Ṁ₂` is the
    # flux with the rates at which the horizons absorb energy, and `D = -ℰ′`.  TaylorT4
    # expands `N/D` as one series and truncates it, and TaylorT5 is the reciprocal of the
    # truncated series of `D/N`.  This item writes both by hand through 2PN.  The term of
    # each order in `N`, relative to its first term, is `n₁` at 1PN, `n₁₅` at 1.5PN, and
    # `n₂` at 2PN, and those of `D` are `d₁`, `d₁₅`, and `d₂`; each is the difference of
    # the package's own values at two orders, divided by the value at 0PN.  Then `N/D` is
    # its value at 0PN times `1 + (n₁ - d₁) + (n₁₅ - d₁₅) + (n₂ - d₂ - n₁d₁ + d₁²)`, and
    # `D/N` is the same with the letters exchanged.  At 0PN the two rates must equal
    # `v̇ₜ₁`, the ratio of the values.  The binaries have aligned spins, no spins, and
    # precessing spins, in four number types.  The two sides combine a few numbers of order
    # one, so they agree to `ϵ = 16eps(T)`, while a term too many or too few, or a wrong
    # product of terms, changes a rate by about `v⁴`, or 4e-3.  The rates are evaluated at
    # every step of an evolution, so they must be inferred, and must not allocate memory.
    # The comparison at every order is made with the stored values of the present package.
    using PostNewtonian: ℱ, ℰ′, Ṁ₁, Ṁ₂, v̇ₜ₁, v̇ₜ₄, v̇ₜ₅
    using .NonspinningStates: nonspinning

    precessing(T) = BBH(;
        M₁=T(6//10),
        M₂=T(4//10),
        χ⃗₁=T.((3//10, 2//10, 4//10)),
        χ⃗₂=T.((-2//10, 1//10, -3//10)),
        v=T(1//4),
    )
    N(b, a) = ℱ(b, a) + Ṁ₁(b, a) + Ṁ₂(b, a)
    D(b, a) = -ℰ′(b, a)
    # The terms of a series at 1PN, 1.5PN, and 2PN, relative to its first term.
    function relative_terms(series, binary)
        s₀, s₁, s₁₅, s₂ = (series(binary, PNApproximation(o)) for o ∈ (0, 1, 3//2, 2))
        return (s₁ - s₀) / s₀, (s₁₅ - s₁) / s₀, (s₂ - s₁₅) / s₀
    end
    # The truncated ratio of two series, relative to its value at 0PN, at each order.
    function ratios((n₁, n₁₅, n₂), (d₁, d₁₅, d₂))
        at_1PN = 1 + (n₁ - d₁)
        at_1½PN = at_1PN + (n₁₅ - d₁₅)
        return at_1PN, at_1½PN, at_1½PN + (n₂ - d₂ - n₁ * d₁ + d₁^2)
    end

    for T ∈ number_types, binary ∈ (black_holes(T), nonspinning(T), precessing(T))
        ϵ = 16eps(T)
        newtonian = v̇ₜ₁(binary, PNApproximation(0))
        @test v̇ₜ₄(binary, PNApproximation(0)) ≈ newtonian rtol = ϵ
        @test v̇ₜ₅(binary, PNApproximation(0)) ≈ newtonian rtol = ϵ
        n, d = relative_terms(N, binary), relative_terms(D, binary)
        for (order, n╱d, d╱n) ∈ zip((1, 3//2, 2), ratios(n, d), ratios(d, n))
            @test v̇ₜ₄(binary, PNApproximation(order)) ≈ newtonian * n╱d rtol = ϵ
            @test v̇ₜ₅(binary, PNApproximation(order)) ≈ newtonian / d╱n rtol = ϵ
        end
        T === Float64 || continue
        for q ∈ (v̇ₜ₄, v̇ₜ₅), a ∈ (PNApproximation(7//2), PNApproximation())
            @test @inferred(q(binary, a)) isa T
            @test allocations(q, binary, a) == 0
        end
    end
end

@testmodule UndeclaredRates begin
    # The rates of TaylorT4 and TaylorT5 written again, without a declaration of the order
    # through which they are complete, so that the effect of the declaration can be seen.
    using PostNewtonian: @formulas
    @formulas module Undeclared
    import PostNewtonian: ℱ, ℰ′, Ṁ₁, Ṁ₂
    iscompatible(binary, approximation) = isnoneccentric(binary)
    @pn_expression ratio = @pn_expansion(-(ℱ + Ṁ₁ + Ṁ₂) / ℰ′)
    @pn_expression reciprocal = 1 / @pn_expansion(-ℰ′ / (ℱ + Ṁ₁ + Ṁ₂))
    end
end

@testitem "v̇ₜ₄ and v̇ₜ₅ stop at the lowest complete order in the ratio" setup = [
    VocabularySamples, NonspinningStates, UndeclaredRates
] begin
    # The complete order of a series is the PN order through which every term is known, and
    # under `TruncateIncomplete` each of the package's expressions stops there.  The rates
    # of TaylorT4 and TaylorT5 are series made from `ℱ`, `Ṁ₁`, `Ṁ₂`, and `ℰ′`, so each is
    # complete only through the lowest of their four complete orders.  Without that
    # declaration, products of the higher coefficients of one series with the lower ones of
    # another would be kept past that order, as in the module `Undeclared`.  This item
    # checks the declared order on binaries without spins, with aligned spins, and with
    # precessing spins, and that each rate has exactly the same value at every order from
    # the complete order on, which is its whole value at that order.  The undeclared rates
    # change there by more than 1e-3 of their value, and the check is exact.  Under the
    # default, `KeepIncomplete`, the declaration must not change anything, so the rates are
    # exactly the undeclared ones at every order.
    using PostNewtonian: ℱ, ℰ′, Ṁ₁, Ṁ₂, v̇ₜ₄, v̇ₜ₅
    using PostNewtonian: complete_order, spin_trait, orbit_trait, TruncateIncomplete
    using .NonspinningStates: nonspinning
    using .UndeclaredRates.Undeclared: ratio, reciprocal

    precessing = BBH(; M₁=0.6, M₂=0.4, χ⃗₁=(0.3, 0.2, 0.4), χ⃗₂=(-0.2, 0.1, -0.3), v=0.25)
    truncated(order) = PNApproximation(order; incomplete=TruncateIncomplete())
    pn_orders = 0:(1 // 2):6
    binaries = (nonspinning() => 5//2, black_holes() => 5//2, precessing => 3//2)
    for (binary, expected) ∈ binaries, (q, undeclared) ∈ (v̇ₜ₄ => ratio, v̇ₜ₅ => reciprocal)
        complete(p) = complete_order(p, spin_trait(binary), orbit_trait(binary))
        @test complete(q) == minimum(complete, (ℱ, Ṁ₁, Ṁ₂, ℰ′)) == expected
        whole = q(binary, PNApproximation(expected))
        for order ∈ pn_orders
            @test q(binary, PNApproximation(order)) ==
                undeclared(binary, PNApproximation(order))
            order ≥ expected && @test q(binary, truncated(order)) == whole
        end
        changes = [undeclared(binary, truncated(o)) / whole - 1 for o ∈ pn_orders]
        @test maximum(abs, changes[pn_orders .≥ expected]) > 1e-3
    end
end
