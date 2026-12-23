@testsnippet PresentModes begin
    # The modes of the strain and of the supermomentum computed by the present package at
    # commit 1a6071dd and stored by `generate_stage5.jl` in `present_package_modes.toml`
    # beside this file, with each mode described in the rewrite's terms in its header.  Its
    # binaries are the binary black holes of `present_package_dynamics.toml`, at
    # `v = 0.375` alone, so this snippet follows `PresentDynamics`, whose `binary` builds
    # them.
    using TOML: TOML

    modes = TOML.parsefile(joinpath(directory, "present_package_modes.toml"))

    # The stored mode of that name at the `k`th order.  Only `Float64` values are stored.
    function old_mode(evaluation, name, k)
        mode = evaluation["Float64"][name]
        return complex(parse(Float64, mode["real"][k]), parse(Float64, mode["imag"][k]))
    end
end

@testitem "h matches the present package" setup = [PresentDynamics, PresentModes] begin
    # Every mode of the strain through `ℓ = 8` is assembled from the same papers as in the
    # present package, at every order through 4PN, the last at which the old code has a
    # term.  The old modes have the sign of Blanchet's basis and are divided by `M`, so
    # the rewrite's mode is `-M` times the stored one.  The one difference is the term of
    # Eq. (330) of Blanchet (2013) at 3.5PN, the first term of the modes (8, odd `m`),
    # which the old code doesn't have, so those modes are compared at 3PN instead.  Terms
    # of a mode can cancel, so the tolerance is relative to the sum of the sizes of the
    # terms through the order, and both values may be off by several roundings, so it is
    # `ϵ = 16eps()`.  An error in a term larger than about `4e-15` of that sum fails.  A
    # failure means a mistake of transcription or of placing in one of the two packages,
    # or a change of convention.
    using PostNewtonian: h, M
    ϵ = 16eps()
    orders = modes["metadata"]["h_pn_orders"]
    for evaluation ∈ modes["evaluations"]
        new = binary(Float64, evaluation["binary"], evaluation["v"])
        for ℓ ∈ 2:8, m ∈ (-ℓ):ℓ
            previous, scale = zero(Complex{Float64}), 0.0
            for (k, order) ∈ enumerate(orders)
                order′ = ℓ == 8 && isodd(m) ? min(order, 3) : order
                value = h[ℓ, m](new, PNApproximation(order′))
                scale += abs(value - previous)
                previous = value
                expected = -M(new) * old_mode(evaluation, "h[$ℓ, $m]", k)
                @test value ≈ expected atol = ϵ * scale
            end
        end
    end
end
