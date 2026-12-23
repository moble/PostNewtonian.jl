@testitem "The flux at 0PN is the Newtonian (32/5) ν² v¹⁰" setup = [
    VocabularySamples, NonspinningStates
] begin
    # The leading term of the energy flux `ℱ`, which is all of it at 0PN, is the
    # Newtonian flux of a quasicircular orbit, `(32/5) ν² v¹⁰` with `G = c = 1`, where `ν`
    # is the reduced mass ratio and `v` the frequency parameter of the package.  It does not
    # depend on the spins or on the total mass.  This item checks it on binaries with and
    # without spins, and with a total mass other than 1, in four number types.  The two
    # sides are products of the same few numbers, so they agree to within `ϵ = 8eps(T)`,
    # while a wrong power of `v` or of `ν`, or a stray factor of the mass, would be wrong
    # by a factor of order one.
    using PostNewtonian: ν, v, ℱ
    using .NonspinningStates: nonspinning

    newtonian = PNApproximation(0)
    for T ∈ number_types
        ϵ = 8eps(T)
        binaries = (
            black_holes(T), black_holes(T; M₁=3, M₂=1, χ₁ˡ=-9//10, χ₂ˡ=1//2), nonspinning(T)
        )
        for binary ∈ binaries
            @test ℱ(binary, newtonian) ≈ 32ν(binary)^2 * v(binary)^10 / 5 rtol = ϵ
            @test ℱ(binary, newtonian) isa T
        end
    end
end

@testitem "Each term of the flux scales as its power of v" setup = [
    VocabularySamples, NonspinningStates
] begin
    # The term of the energy flux `ℱ` at PN order `k` is the Newtonian `(32/5) ν² v¹⁰`
    # times `v^(2k)` times a function of the masses, the spins, and, at 3PN, 4PN, 4.5PN,
    # 5PN, and 5.5PN, of `ln v`, and at 6PN of `ln v` and its square, because the PN order
    # is counted by `c` and `v` stands for `v/c`.  So the term at the power `n = 2k` of
    # `1/c` is `v^(10 + n)` times a coefficient that does not depend on `v`, and doubling
    # `v` with everything else fixed multiplies it by `2^(10 + n)`.  Where the term has a
    # logarithm, the coefficient is instead affine in `ln v`, so with `f(v)` the term
    # divided by `v^(10 + n)`, `f(4v) + f(v) = 2f(2v)`, and where it has the square of the
    # logarithm, it is quadratic, so `f(8v) + 3f(2v) = 3f(4v) + f(v)`.  This item checks
    # each at three speeds, on binaries with and without spins, in four number types.
    # Doubling is exact in floating point, and each side is within a few roundings, so
    # `ϵ = 8eps(T)` is the tolerance, while a term with the wrong power of `v` would be
    # wrong by a factor of 2 at least.  The series runs through 6PN, and it does not have a
    # term at 0.5PN.
    using PostNewtonian: expansion, NoTerm, ℱ
    using .NonspinningStates: nonspinning

    pn = PNApproximation()
    logarithmic = (6, 8, 9, 10, 11)
    squared = (12,)
    for T ∈ number_types, speed ∈ (1//10, 3//20, 1//5)
        ϵ = 8eps(T)
        for make ∈ (black_holes, nonspinning)
            terms = [
                expansion(ℱ, make(T; v=k * speed), pn).coefficients for k ∈ (1, 2, 4, 8)
            ]
            @test all(length.(terms) .== 13)
            @test all(t -> t[2] isa NoTerm, terms)
            for n ∈ (0, 2:12...)
                f = [terms[k][n + 1] / T(2)^((k - 1) * (10 + n)) for k ∈ 1:4]
                if n ∈ squared
                    @test f[4] + 3f[2] ≈ 3f[3] + f[1] rtol = ϵ
                elseif n ∈ logarithmic
                    @test f[3] + f[1] ≈ 2f[2] rtol = ϵ
                else
                    @test f[2] ≈ f[1] rtol = ϵ
                end
            end
        end
    end
end

@testitem "The flux is complete through 4.5PN, or 3PN with aligned spins" setup = [
    VocabularySamples, NonspinningStates
] begin
    # The energy flux `ℱ` has every term without spins through 4.5PN, from Blanchet (2024),
    # and beyond that only the terms of a test mass, so for a binary without spins it is
    # complete through 4.5PN.  With spins along `ℓ̂`, the spin–spin terms of the tail at
    # 3.5PN are missing, so it is complete through 3PN, and with spins in other
    # directions, the terms quadratic in the components of the spins across `ℓ̂` at 2PN
    # are missing, so through 1.5PN.  These orders are declared by `complete_order` for the
    # traits of the state, and the series is stopped there under `TruncateIncomplete`.  The
    # state `Nonspinning` has the trait `NoSpins`, and `Quasicircular` has `AlignedSpins`.
    # The series at 6PN under `TruncateIncomplete` must be exactly the series at the
    # complete order, which differs from the series one half order higher, and an order
    # below the complete one must not change.  A failure means that a binary would be
    # evolved with a partial term when the caller asked for complete terms only.
    using PostNewtonian: complete_order, NoSpins, AlignedSpins, GenericSpins
    using PostNewtonian: NoneccentricOrbit, TruncateIncomplete, ℱ
    using .NonspinningStates: nonspinning

    @test complete_order(ℱ, NoSpins, NoneccentricOrbit) == 9//2
    @test complete_order(ℱ, AlignedSpins, NoneccentricOrbit) == 3
    @test complete_order(ℱ, GenericSpins, NoneccentricOrbit) == 3//2

    truncated(order) = PNApproximation(order; incomplete=TruncateIncomplete())
    for T ∈ number_types
        binary = nonspinning(T)
        @test ℱ(binary, truncated(6)) == ℱ(binary, PNApproximation(9//2))
        @test ℱ(binary, truncated(6)) != ℱ(binary, PNApproximation(5))
        @test ℱ(binary, truncated(1)) == ℱ(binary, PNApproximation(1))

        binary = black_holes(T)
        @test ℱ(binary, truncated(6)) == ℱ(binary, PNApproximation(3))
        @test ℱ(binary, truncated(6)) != ℱ(binary, PNApproximation(7//2))
        @test ℱ(binary, truncated(1)) == ℱ(binary, PNApproximation(1))
    end
end

@testitem "Other conventions are outside the domain of the flux" setup = [
    VocabularySamples, NonspinningStates
] begin
    # The spin–orbit terms of the energy flux `ℱ` are those of Marsat et al. (2013), whose
    # domain names harmonic coordinates and the spins of conserved norm under the
    # covariant condition.  The terms without spins, of Blanchet (2024), do not depend on
    # either convention.  The two series are added as they stand, so `IncompatibleBinary`
    # is raised by the flux for an approximation in ADM coordinates, or with the canonical
    # spins of Newton and Wigner, even for a binary without spins, whose spin–orbit terms
    # vanish.  The formula of Marsat et al. is named in the error.  A failure means that
    # the flux would be evaluated in conventions other than those of its terms.
    using PostNewtonian: IncompatibleBinary, ADM, CanonicalNewtonWigner, ℱ
    using .NonspinningStates: nonspinning

    for T ∈ (Float64, BigFloat), binary ∈ (black_holes(T), nonspinning(T))
        for approximation ∈ (
            PNApproximation(; coordinates=ADM()),
            PNApproximation(3; spin_variables=CanonicalNewtonWigner()),
        )
            @test_throws IncompatibleBinary ℱ(binary, approximation)
            @test_throws "MarsatEtAl2013.ℱₛ" ℱ(binary, approximation)
        end
    end
end

@testitem "The flux has a public ASCII name" begin
    # A caller who cannot type `ℱ` writes `gw_energy_flux`, the name of the present
    # package.  This item checks that both names are one quantity, that each spelling is
    # found from the other, and that both are public but not exported.  A failure means
    # that a name is missing from the public names, is exported, or reaches a different
    # quantity.
    using PostNewtonian: PostNewtonian, ascii_name, unicode_name, gw_energy_flux, ℱ

    @test gw_energy_flux === ℱ
    @test ascii_name(:ℱ) === :gw_energy_flux
    @test unicode_name(:gw_energy_flux) === :ℱ
    for name ∈ (:ℱ, :gw_energy_flux)
        @test Base.ispublic(PostNewtonian, name)
        @test !Base.isexported(PostNewtonian, name)
    end
end
