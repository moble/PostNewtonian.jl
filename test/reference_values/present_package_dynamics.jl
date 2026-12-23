@testsnippet PresentDynamics begin
    # The values of the dynamics computed by the present package at commit 1a6071dd and
    # stored by `generate_stage5.jl` in `present_package_dynamics.toml` beside this file,
    # with each value described in the rewrite's terms in its header, and the same binaries
    # as binaries of the rewrite.
    using TOML: TOML
    using Quaternionic: Rotor
    using PostNewtonian: BHNS, NSNS, BinaryState, NeutronStar

    directory = joinpath(pkgdir(PostNewtonian), "test", "reference_values")
    stored = TOML.parsefile(joinpath(directory, "present_package_dynamics.toml"))
    bits = stored["metadata"]["bigfloat_precision"]
    pn_orders = stored["metadata"]["pn_orders"]

    # The binary of that name at the speed `v`, in the number type `T`.  The old code set
    # `κ = λ = 1` for every body, so each neutron star is built with those values.  The
    # stored numbers are dyadic, so they are the same in every number type.
    function binary(T, name, v)
        p = stored["binaries"][name]
        state = BinaryState(;
            M₁=T(p["M₁"]),
            M₂=T(p["M₂"]),
            χ⃗₁=Tuple(T.(p["χ⃗₁"])),
            χ⃗₂=Tuple(T.(p["χ⃗₂"])),
            R=Rotor(T.(p["R"])...),
            v=T(v),
            Φ=zero(T),
        )
        star(Λ) = NeutronStar(T(Λ), 1, 1)
        p["kind"] == "BBH" && return BBH(state)
        p["kind"] == "BHNS" && return BHNS(state, star(p["Λ₂"]))
        return NSNS(state, star(p["Λ₁"]), star(p["Λ₂"]))
    end

    # Whether the binary of that name has a spin.
    function spinning(name)
        p = stored["binaries"][name]
        return any(!iszero, p["χ⃗₁"]) || any(!iszero, p["χ⃗₂"])
    end

    # The stored value of `key` in the number type `T`, at the `k`th order when `k` is
    # given.  A vector is read from its components in the inertial frame.
    function old(evaluation, T, key, k...)
        value = evaluation[string(T)][key]
        value isa AbstractDict || return parse(T, value[k...])
        return [parse(T, value[component][k...]) for component ∈ ("x", "y", "z")]
    end
end

@testitem "ℰ and ℱ match the present package at every order" setup = [PresentDynamics] begin
    # The binding energy `ℰ` and the energy flux `ℱ` are assembled from the same papers as
    # in the present package, so on every stored binary, at every order through 6PN, each
    # must equal the stored value.  The tolerance is `ϵ = 8eps(T) + 8eps(BigFloat)`, as in
    # `present_package.jl`, so an error in any term larger than about `2e-15` of the whole
    # value fails in `Float64`, and one larger than about `3e-76`, which is
    # `16eps(BigFloat)`, in `BigFloat`.  The one exception is a binary with spins in
    # `BigFloat` from 3PN on: the old code set `κ` to the integer 1, so quotients such as
    # `25 * κ₊ / 6` in its spin–spin terms were divided in `Float64`, which changes the old
    # values by up to about `6e-19` of the whole, so those are compared to `eps(Float64)`
    # instead, about `2e-16`.
    using PostNewtonian: ℰ, ℱ
    setprecision(BigFloat, bits) do
        for T ∈ (Float64, BigFloat), evaluation ∈ stored["evaluations"]
            name = evaluation["binary"]
            new = binary(T, name, evaluation["v"])
            for (q, key) ∈ ((ℰ, "binding_energy"), (ℱ, "gw_energy_flux"))
                for (k, order) ∈ enumerate(pn_orders)
                    rounded = T === BigFloat && spinning(name) && order ≥ 3
                    ϵ = rounded ? eps(Float64) : 8eps(T) + 8eps(BigFloat)
                    value = q(new, PNApproximation(order))
                    @test value ≈ old(evaluation, T, key, k) rtol = ϵ
                end
            end
        end
    end
end

@testitem "γₚₙ and r match the present package" setup = [PresentDynamics] begin
    # The 3PN term of the series for `γₚₙ` contains `ln(r/r₀′)`.  The old code dropped
    # it by default, and kept it when `r₀′ = M`, which is the rewrite's default.  So on
    # every stored binary, `γₚₙ` and `r` must equal the old values that kept the logarithm
    # at every order through 6PN, and the old default values below 3PN, where the two do
    # not differ.  The tolerance is that of the energy and the flux, and so is its
    # exception for spins in `BigFloat`, since the 3PN spin–spin terms of the old series
    # were rounded in the same way.  So an error larger than about `2e-15` of the value
    # fails in `Float64`, and one larger than about `3e-76` in `BigFloat`, or `2e-16` in
    # the exception.  A failure means a mistake in a term of the series or in the solution
    # for `γₚₙ`, whose iteration must converge to a few roundings.
    using PostNewtonian: γₚₙ, r
    quantities = (
        (γₚₙ, "inverse_separation_with_logarithm", "inverse_separation"),
        (r, "separation_with_logarithm", "separation"),
    )
    setprecision(BigFloat, bits) do
        for T ∈ (Float64, BigFloat), evaluation ∈ stored["evaluations"]
            name = evaluation["binary"]
            new = binary(T, name, evaluation["v"])
            for (q, logarithmic, default) ∈ quantities, (k, order) ∈ enumerate(pn_orders)
                rounded = T === BigFloat && spinning(name) && order ≥ 3
                ϵ = rounded ? eps(Float64) : 8eps(T) + 8eps(BigFloat)
                value = q(new, PNApproximation(order))
                @test value ≈ old(evaluation, T, logarithmic, k) rtol = ϵ
                order < 3 || continue
                @test value ≈ old(evaluation, T, default, k) rtol = ϵ
            end
        end
    end
end

@testitem "The precession matches the present package" setup = [PresentDynamics] begin
    # The precession of the spins, `Ω⃗ᵪ₁` and `Ω⃗ᵪ₂`, and that of the orbit, `Ω⃗ₚ`, take
    # their spin–spin terms from Kidder (1995) and Racine (2008) with the vocabulary's
    # separation `r`, where the old code wrote `M/v²`.  Replacing `r` by `M/v²` therefore
    # makes the precession of the spins equal to the old values at every order.  Below
    # order 1, the series `Γ` for `γₚₙ` has only its first term, so the solved `r` is
    # `M/v²`, and the two agree without a replacement.  The precession of the orbit also
    # differs in its first term, `ϖ⃗` of Bohé et al. (2012), whose factor `γₚₙ` the old code
    # took without the logarithm.  With `x = (v/c)²`, the factor is `x` under the
    # replacement, so adding `(γ_old / x - 1) ϖ⃗` to the rewrite's value, with `γ_old` the
    # stored `γₚₙ` of the old default, must give the old value.  Without the replacement,
    # the differences are large: 19% and 45% in the components of `Ω⃗ᵪ₁` across `ℓ̂` on
    # `precessing_unequal` at `v = 0.25` and `v = 0.375`, and on `precessing` at
    # `v = 0.375`, a factor of 9 in the `x` component of `Ω⃗ₚ` at 6PN.  So `Ω⃗ᵪ₁` and `Ω⃗ₚ`
    # are also compared without it, at 3PN on `precessing_unequal` at `v = 0.375`, with
    # values computed from the stored ones alone.  With `γ` the old `γₚₙ` that kept the
    # logarithm, the spin–spin terms, which are the old value at 0.5PN less that at 0PN,
    # were multiplied by `(γ/x)³`, or by `(γ/x)⁵` in `Ω⃗ₚ`, and `ϖ⃗` by `γ / γ_old`.
    # The tolerance is that of the energy and the flux, but in `Float64` it is twice as
    # large for `Ω⃗ₚ`, because its terms partly cancel at 1PN, and it is relative to the
    # length of the vector.  So an error larger than about `2e-15` of that length fails in
    # `Float64`, or `4e-15` for `Ω⃗ₚ`, and one larger than about `4e-76` in `BigFloat`.  A
    # binary with a neutron star must be refused at every order, since the terms of Racine
    # (2008) hold only for black holes.  A failure means a mistake in the placing or the
    # transcription of a term.
    using PostNewtonian: Ω⃗ᵪ₁, Ω⃗ᵪ₂, Ω⃗ₚ, BoheEtAl2012, IncompatibleBinary, M, r, v, x
    using PostNewtonian: isbinaryblackhole
    quantities = (
        (Ω⃗ᵪ₁, "spin1_precession_rate"),
        (Ω⃗ᵪ₂, "spin2_precession_rate"),
        (Ω⃗ₚ, "orbital_precession_rate"),
    )
    components(vector) = [vector.x, vector.y, vector.z]
    setprecision(BigFloat, bits) do
        for T ∈ (Float64, BigFloat), evaluation ∈ stored["evaluations"]
            new = binary(T, evaluation["binary"], evaluation["v"])
            for (q, key) ∈ quantities, (k, order) ∈ enumerate(pn_orders)
                if !isbinaryblackhole(new)
                    @test_throws IncompatibleBinary q(new, PNApproximation(order))
                    continue
                end
                ϵ = (q === Ω⃗ₚ ? 16 : 8) * eps(T) + 8eps(BigFloat)
                expected = old(evaluation, T, key, k)
                approximation = PNApproximation(order, r => M(new) / v(new)^2)
                value = components(q(new, approximation))
                if q === Ω⃗ₚ
                    γ_old = old(evaluation, T, "inverse_separation", k)
                    ϖ⃗ = components(BoheEtAl2012.ϖ⃗(new, approximation))
                    value += (γ_old / x(new) - 1) * ϖ⃗
                end
                @test value ≈ expected rtol = ϵ
                order < 1 || continue
                @test components(q(new, PNApproximation(order))) ≈ expected rtol = ϵ
            end
        end
    end

    defaults = (
        Ω⃗ᵪ₁ => [0.0009225327358802641, -0.00010644608490926124, 0.003308285892756977],
        Ω⃗ₚ => [0.0039663515633667655, 0.0, 0.0],
    )
    new = binary(Float64, "precessing_unequal", 0.375)
    for (q, expected) ∈ defaults
        @test components(q(new, PNApproximation(3))) ≈ expected rtol = 8eps()
    end
end

@testitem "The absorption at the horizons matches the present package" setup = [
    PresentDynamics
] begin
    # The rates at which the horizons absorb mass, `Ṁ₁` and `Ṁ₂`, and spin, `Ṡ₁` and `Ṡ₂`,
    # are the formulas of Alvi (2001) in both packages, and the mass rates enter 2.5PN
    # after the first term of the flux in both, so on every stored binary black hole, at
    # every order, each must equal the stored value to the tolerance of the energy and the
    # flux.  So an error larger than about `2e-15` of a rate fails in `Float64`, and one
    # larger than about `3e-76` in `BigFloat`, and where the old rate is zero, as that of
    # the mass is below 2.5PN, the new one must be exactly zero.  A binary with a neutron
    # star must be refused at every order, since Alvi's formulas hold only for black holes.
    # A failure means a mistake in the transcription or the placing of a rate.
    using PostNewtonian: Ṁ₁, Ṁ₂, Ṡ₁, Ṡ₂, IncompatibleBinary, isbinaryblackhole
    quantities = (
        (Ṁ₁, "horizon1_mass_rate"),
        (Ṁ₂, "horizon2_mass_rate"),
        (Ṡ₁, "horizon1_spin_rate"),
        (Ṡ₂, "horizon2_spin_rate"),
    )
    setprecision(BigFloat, bits) do
        for T ∈ (Float64, BigFloat), evaluation ∈ stored["evaluations"]
            new = binary(T, evaluation["binary"], evaluation["v"])
            ϵ = 8eps(T) + 8eps(BigFloat)
            for (q, key) ∈ quantities, (k, order) ∈ enumerate(pn_orders)
                if isbinaryblackhole(new)
                    value = q(new, PNApproximation(order))
                    @test value ≈ old(evaluation, T, key, k) rtol = ϵ
                else
                    @test_throws IncompatibleBinary q(new, PNApproximation(order))
                end
            end
        end
    end
end

@testitem "The estimates of merger match the present package" setup = [
    PresentDynamics, NonspinningStates
] begin
    # The frequency of the ISCO is the fit of Hanna et al. (2008) in both packages, but
    # the old `ΩISCO` is twice the rewrite's `Ω_ISCO`, and the old code rounded `6^(3/2)`
    # to `Float64`, so `BigFloat` values are compared to `eps(Float64)`.  The fit is for
    # bodies without spins, which the rewrite decides by the type of the state, so it is
    # evaluated on a state without spins that has the stored masses.  The time to merger
    # is Peters's formula in both.
    # The old code clamped the range of the up–down instability to `[0, 1/M]`, and gave
    # `1/M` for a binary that is not up–down.  The lower frequency `Ω_ud₊` must equal the
    # old one where that lies inside the range, which is so for three of the binaries, at
    # two speeds in two number types.  The old upper frequency is the clamp `1/M` on every
    # binary, so on the same three, `Ω_ud₋` must obey Kepler's law, `Ω² r³ = M`, at the
    # smaller separation `r_ud₋` of Gerosa et al. (2015b).  The number of these evaluations
    # is checked exactly, so that a comparison that stops being made is found.
    # The tolerance is that of the energy and the flux, so an error larger than about
    # `2e-15` of a value fails in `Float64`, and one larger than about `3e-76` in
    # `BigFloat`, or `2e-16` for the ISCO.  For `Ω_ud₊` and `Ω_ud₋` it is doubled, because
    # a sixth power multiplies the rounding of its base by six.  A failure means a mistake
    # in the module of Hanna et al. or Gerosa et al., or in the factor that converts a
    # frequency.
    using PostNewtonian: Ω_ISCO, τ, Ω_ud₊, Ω_ud₋, M, aligned, GerosaEtAl2015b
    using .NonspinningStates: Nonspinning
    compared = Ref(0)
    setprecision(BigFloat, bits) do
        for T ∈ (Float64, BigFloat), evaluation ∈ stored["evaluations"]
            new = binary(T, evaluation["binary"], evaluation["v"])
            values = evaluation[string(T)]
            ϵ = 8eps(T) + 8eps(BigFloat)

            p = stored["binaries"][evaluation["binary"]]
            state = Nonspinning(T(p["M₁"]), T(p["M₂"]), T(evaluation["v"]), zero(T))
            ϵ_ISCO = T === BigFloat ? eps(Float64) : ϵ
            Ω = Ω_ISCO(BBH(state))
            @test 2Ω ≈ parse(T, values["isco_angular_frequency"]) rtol = ϵ_ISCO
            @test Ω / π ≈ parse(T, values["isco_gw_frequency"]) rtol = ϵ_ISCO

            expected = parse(T, values["estimated_time_to_merger"])
            @test τ(new, PNApproximation()) ≈ expected rtol = ϵ

            expected = parse(T, values["up_down_instability"]["lower"])
            0 < expected < 1 / M(new) || continue
            @test Ω_ud₊(new) ≈ expected rtol = 2ϵ
            separation = GerosaEtAl2015b.r_ud₋(aligned(new))
            @test Ω_ud₋(new)^2 * separation^3 ≈ M(new) rtol = 2ϵ
            compared[] += 1
        end
    end
    @test compared[] == 12
end
