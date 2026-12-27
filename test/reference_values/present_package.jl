@testsnippet PresentPackage begin
    # The values computed by the present package at commit 1a6071dd and stored by
    # `generate.jl` in `present_package.toml` beside this file, and the same binaries as
    # states of the rewrite.  In the rewrite's terms, `binding_energy` is `ℰ`,
    # `gw_energy_flux` is `ℱ`, and `h22_real` and `h22_imag` are the (2,2) mode of the old
    # `h!` in the same co-orbital frame, with `x̂` along `n̂` and `ẑ` along `ℓ̂` and without
    # the phase, but normalized as `r h / M` and with the sign of Blanchet's basis, so
    # `h[2, 2]` is `-M` times it.  The value at an order is the sum of every term through
    # that order.
    using TOML: TOML
    using PostNewtonian: h, ℰ, ℱ

    stored = TOML.parsefile(
        joinpath(pkgdir(PostNewtonian), "test", "reference_values", "present_package.toml")
    )
    bits = stored["metadata"]["bigfloat_precision"]
    pn_orders = stored["metadata"]["pn_orders"]
    quantities = (binding_energy=ℰ, gw_energy_flux=ℱ, h22=h[2, 2])

    # The stored value of a quantity at the `k`th order, read from the values computed in
    # `BigFloat`, with the (2,2) mode converted to the rewrite's.
    function old(evaluation, key::Symbol, k)
        value(name) = parse(BigFloat, evaluation["BigFloat"][name][k]; precision=bits)
        key === :h22 || return value(String(key))
        parameters = stored["binaries"][evaluation["binary"]]
        mass = big(parameters["M₁"]) + big(parameters["M₂"])
        return -mass * complex(value("h22_real"), value("h22_imag"))
    end

    # The binary of that name at the speed `v`, in the number type `T`.  The stored
    # numbers are dyadic, so they are the same in every number type.
    function binary(T, name, v)
        p = stored["binaries"][name]
        return Binary(
            Quasicircular(T(p["M₁"]), T(p["M₂"]), T(p["χ₁ˡ"]), T(p["χ₂ˡ"]), T(v), zero(T))
        )
    end
end

@testitem "ℰ, ℱ, and h[2, 2] match the present package without spins" setup = [
    PresentPackage
] begin
    # Without spins, the same equations are transcribed in both packages: the binding energy
    # `ℰ` through 3.5PN from Eq. (4.6) of Bohé et al. (2012), the energy flux `ℱ` through
    # 4.5PN from Eq. (483) of Blanchet (2024), and the (2,2) mode through 3.5PN from
    # Eq. (328) of Blanchet (2013).  So at each of those orders, on two binaries without
    # spins at two speeds, the value of the rewrite must equal the stored value.  The stored
    # values are those computed in `BigFloat` of 256 bits, which agree with a computation in
    # 512 bits to within five roundings, and the rewrite's are within a few roundings of
    # their number type, so the tolerance is `ϵ = 8eps(T) + 8eps(BigFloat)`.  An error in
    # any term larger than about `2e-15` of the whole value fails in `Float64`, and one
    # larger than about `1e-75` in `BigFloat`.  A failure means a mistake of transcription
    # in one of the two packages, or a change of convention, such as the sign or the
    # normalization of the mode.
    limits = (binding_energy=7//2, gw_energy_flux=9//2, h22=7//2)
    setprecision(BigFloat, bits) do
        for T ∈ (Float64, BigFloat), evaluation ∈ stored["evaluations"]
            p = stored["binaries"][evaluation["binary"]]
            iszero(p["χ₁ˡ"]) && iszero(p["χ₂ˡ"]) || continue
            ϵ = 8eps(T) + 8eps(BigFloat)
            new = binary(T, evaluation["binary"], evaluation["v"])
            for (key, q) ∈ pairs(quantities), (k, order) ∈ enumerate(pn_orders)
                order ≤ limits[key] || continue
                @test q(new, PNApproximation(order)) ≈ old(evaluation, key, k) rtol = ϵ
            end
        end
    end
end

@testitem "Parts odd and even in the spins match the present package" setup = [
    PresentPackage
] begin
    # Each binary with spins is stored with a partner whose spins are reversed, so the
    # part of a quantity that is odd in the spins is half the difference of the two, and
    # the even part is half the sum.  Through 3PN, the odd parts of the binding energy
    # `ℰ` and of the energy flux `ℱ` are the spin–orbit terms of Bohé et al. (2012) and
    # Marsat et al. (2013) in both packages; beyond that the present package has terms
    # cubic in the spins.  Below 2PN, neither package has terms quadratic in the spins, so
    # the even parts of `ℰ`, `ℱ`, and the (2,2) mode are their parts without spins.  The
    # odd part of the mode is not compared, because the rewrite's mode does not have spin
    # terms yet.  The tolerance is that of the comparison without spins, relative to the
    # sum of the two whole values, because each value is rounded as a whole before the
    # parts are formed.  A failure means a mistake in the spin terms or in the definition
    # of the spins, such as the sign of `Σ⃗`, in one of the two packages.
    setprecision(BigFloat, bits) do
        for T ∈ (Float64, BigFloat), evaluation ∈ stored["evaluations"]
            name, v = evaluation["binary"], evaluation["v"]
            p = stored["binaries"][name]
            haskey(p, "opposite") && p["opposite"] > name || continue
            opposite(e) = e["binary"] == p["opposite"] && e["v"] == v
            partner = only(filter(opposite, stored["evaluations"]))
            ϵ = 8eps(T) + 8eps(BigFloat)
            new, new′ = binary(T, name, v), binary(T, p["opposite"], v)
            for (key, q) ∈ pairs(quantities), (k, order) ∈ enumerate(pn_orders)
                a = q(new, PNApproximation(order))
                a′ = q(new′, PNApproximation(order))
                b, b′ = old(evaluation, key, k), old(partner, key, k)
                scale = abs(b) + abs(b′)
                if key !== :h22 && order ≤ 3
                    @test a - a′ ≈ b - b′ atol = ϵ * scale
                end
                if order < 2
                    @test a + a′ ≈ b + b′ atol = ϵ * scale
                end
            end
        end
    end
end
