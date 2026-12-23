@testitem "The binding energy at 0PN is the Newtonian -μv²/2" setup = [
    VocabularySamples, NonspinningStates
] begin
    # The leading term of the binding energy `ℰ`, which is all of it at 0PN, is the
    # Newtonian energy of a quasicircular orbit, `-μv²/2` with `G = c = 1`, where `μ` is the
    # reduced mass and `v` the frequency parameter of the package.  It does not depend on
    # the spins, and its derivative by `v`, `ℰ′` at 0PN, is `-μv`.  This item checks both
    # on binaries with and without spins, and with a total mass other than 1, in four
    # number types.  The two sides are products of the same few numbers, so they agree to
    # within `ϵ = 8eps(T)`, while a wrong power of `v` or of a mass would be wrong by a
    # factor of order one.
    using PostNewtonian: μ, v, ℰ, ℰ′
    using .NonspinningStates: nonspinning

    newtonian = PNApproximation(0)
    for T ∈ number_types
        ϵ = 8eps(T)
        binaries = (
            black_holes(T), black_holes(T; M₁=3, M₂=1, χ₁ˡ=-9//10, χ₂ˡ=1//2), nonspinning(T)
        )
        for binary ∈ binaries
            @test ℰ(binary, newtonian) ≈ -μ(binary) * v(binary)^2 / 2 rtol = ϵ
            @test ℰ′(binary, newtonian) ≈ -μ(binary) * v(binary) rtol = ϵ
            @test ℰ(binary, newtonian) isa T
        end
    end
end

@testitem "Each term of the binding energy scales as its power of v" setup = [
    VocabularySamples, NonspinningStates
] begin
    # The term of the binding energy `ℰ` at PN order `k` is the Newtonian `-μv²/2` times
    # `v^(2k)` times a function of the masses and the spins alone, because the PN order is
    # counted by `c` and `v` stands for `v/c`.  So the term at the power `n = 2k` of `1/c`
    # is `v^(2 + n)` times a coefficient that does not depend on `v`, and doubling `v` with
    # everything else fixed multiplies it by `2^(2 + n)`.  At 4PN, 5PN, and 6PN the term has
    # a logarithm, and the coefficient is instead affine in `ln v`, so with `f(v)` the term
    # divided by `v^(2 + n)`, `f(4v) + f(v) = 2f(2v)`.  This item checks both at three
    # speeds, on binaries with and without spins, in four number types.  Doubling is exact
    # in floating point, and each side is within a few roundings, so `ϵ = 8eps(T)` is the
    # tolerance, or `2ϵ` for the second relation, which adds three values that partly
    # cancel; a term with the wrong power of `v` would be wrong by a factor of 2 at least.
    # The series runs through 6PN, and it does not have a term at 0.5PN or 4.5PN.
    using PostNewtonian: expansion, NoTerm, ℰ
    using .NonspinningStates: nonspinning

    pn = PNApproximation()
    logarithmic = (8, 10, 12)
    for T ∈ number_types, speed ∈ (1//10, 3//20, 1//5)
        ϵ = 8eps(T)
        for make ∈ (black_holes, nonspinning)
            terms = (
                expansion(ℰ, make(T; v=speed), pn).coefficients,
                expansion(ℰ, make(T; v=2speed), pn).coefficients,
                expansion(ℰ, make(T; v=4speed), pn).coefficients,
            )
            @test all(length.(terms) .== 13)
            @test all(t -> t[2] isa NoTerm && t[10] isa NoTerm, terms)
            for n ∈ (0, 2:8..., 10:12...)
                f = (
                    terms[1][n + 1],
                    terms[2][n + 1] / 2^(2 + n),
                    terms[3][n + 1] / 4^(2 + n),
                )
                if n ∈ logarithmic
                    @test f[3] + f[1] ≈ 2f[2] rtol = 2ϵ
                else
                    @test f[2] ≈ f[1] rtol = ϵ
                end
            end
        end
    end
end

@testitem "The energy is complete through 4.5PN, or 3.5PN with aligned spins" setup = [
    VocabularySamples, NonspinningStates
] begin
    # Without spins, the binding energy `ℰ` is complete through 4.5PN, because Trestini
    # (2025) showed that the energy that enters the balance of energy has the form of the
    # conservative energy only through 4.5PN, as noted in the module of Bini and Damour.
    # With spins along `ℓ̂`, the spin–spin terms at 4PN are missing, so it is complete
    # through 3.5PN, and with spins in other directions, the terms quadratic in the
    # components of the spins across `ℓ̂` at 2PN are missing, so through 1.5PN.  These
    # orders are declared by `complete_order` for the traits of the state, and the series
    # is stopped there under `TruncateIncomplete`.  The state `Nonspinning` has the trait
    # `NoSpins`, and `Quasicircular` has `AlignedSpins`.  The series at 6PN under
    # `TruncateIncomplete` must be exactly the series at the complete order, which differs
    # from the series one half order higher, and an order below the complete one must not
    # change.  A failure means that a binary would be evolved with a partial term when the
    # caller asked for complete terms only.
    using PostNewtonian: complete_order, NoSpins, AlignedSpins, GenericSpins
    using PostNewtonian: NoneccentricOrbit, TruncateIncomplete, ℰ, ℰ′
    using .NonspinningStates: nonspinning

    for q ∈ (ℰ, ℰ′)
        @test complete_order(q, NoSpins, NoneccentricOrbit) == 9//2
        @test complete_order(q, AlignedSpins, NoneccentricOrbit) == 7//2
        @test complete_order(q, GenericSpins, NoneccentricOrbit) == 3//2
    end

    truncated(order) = PNApproximation(order; incomplete=TruncateIncomplete())
    for T ∈ number_types, q ∈ (ℰ, ℰ′)
        binary = nonspinning(T)
        @test q(binary, truncated(6)) == q(binary, PNApproximation(9//2))
        @test q(binary, truncated(6)) != q(binary, PNApproximation(5))
        @test q(binary, truncated(1)) == q(binary, PNApproximation(1))

        binary = black_holes(T)
        @test q(binary, truncated(6)) == q(binary, PNApproximation(7//2))
        @test q(binary, truncated(6)) != q(binary, PNApproximation(4))
        @test q(binary, truncated(1)) == q(binary, PNApproximation(1))
    end
end

@testitem "ℰ′ is the derivative by v of each term of the energy" setup = [
    VocabularySamples, NonspinningStates
] begin
    # `ℰ′ = Derivative(ℰ, v)` is evaluated with dual numbers, once, and its series is the
    # series of the binding energy `ℰ` with each coefficient differentiated.  Each term of
    # `ℰ` at the power `n` of `1/c` is in proportion to `v^(2 + n)`, so its derivative is
    # exactly `(2 + n)/v` times the term.  This item compares each coefficient and the
    # value of `ℰ′` with that, on binaries with and without spins, in four number types,
    # to within `ϵ = 8eps(T)`; a wrong power would be wrong by a factor of order one.  A
    # caller's own dual numbers nest outside those of `ℰ′`: the caller's derivative of `ℰ`
    # by `v` is `ℰ′`, and that of `ℰ′` is the second derivative, `(2 + n)(1 + n)/v²` times
    # each term, both to within `ϵ`.  From 4PN on, the terms have logarithms, so the series
    # are taken through 3.5PN.
    using PostNewtonian: expansion, NoTerm, Quasicircular, ℰ, ℰ′
    using .NonspinningStates: nonspinning
    using ForwardDiff: derivative

    pn = PNApproximation(7//2)
    present = (1, 3:8...)
    for T ∈ number_types, make ∈ (black_holes, nonspinning)
        ϵ = 8eps(T)
        binary = make(T)
        speed = T(1//4)
        terms = expansion(ℰ, binary, pn).coefficients
        derivatives = expansion(ℰ′, binary, pn).coefficients
        @test derivatives[2] isa NoTerm
        for i ∈ present
            @test derivatives[i] ≈ (1 + i) * terms[i] / speed rtol = ϵ
        end
        @test ℰ′(binary, pn) ≈ sum((1 + i) * terms[i] / speed for i ∈ present) rtol = ϵ
        @test ℰ′(binary, pn) isa T
    end

    ϵ = 8eps()
    at(u) = BBH(Quasicircular(promote(0.6, 0.4, 0.3, -0.2, u, 1.0)...))
    terms = expansion(ℰ, at(0.25), pn).coefficients
    second = sum((1 + i) * i * terms[i] / 0.25^2 for i ∈ present)
    @test derivative(u -> ℰ(at(u), pn), 0.25) ≈ ℰ′(at(0.25), pn) rtol = ϵ
    @test derivative(u -> ℰ′(at(u), pn), 0.25) ≈ second rtol = ϵ
end

@testitem "The energy and its derivative have public ASCII names" begin
    # A caller who cannot type `ℰ` writes `binding_energy`, and `ℰ′` is
    # `binding_energy_deriv`, the names of the present package.  This item checks that
    # each pair of names is one quantity, that each spelling is found from the other, and
    # that all four names are public but not exported.  A failure means that a name is
    # missing from the public names, is exported, or reaches a different quantity.
    using PostNewtonian: PostNewtonian, ascii_name, unicode_name

    for (unicode, ascii) ∈ (:ℰ => :binding_energy, :ℰ′ => :binding_energy_deriv)
        @test getglobal(PostNewtonian, ascii) === getglobal(PostNewtonian, unicode)
        @test ascii_name(unicode) === ascii
        @test unicode_name(ascii) === unicode
        for name ∈ (unicode, ascii)
            @test Base.ispublic(PostNewtonian, name)
            @test !Base.isexported(PostNewtonian, name)
        end
    end
end
