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
