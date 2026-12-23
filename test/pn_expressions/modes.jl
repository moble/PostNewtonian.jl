@testitem "The leading modes are those of Blanchet (2013) with a sign" setup = [
    VocabularySamples
] begin
    # The modes `h[ℓ, m]` of the strain in the co-orbital frame are the amplitudes of
    # Blanchet (2013) times `-2Mνx√(16π/5)`, with `G = c = 1`, where `M` is the total mass,
    # `ν` the reduced mass ratio, and `x = v²`.  The minus sign is the change from
    # Blanchet's basis of the polarizations to the package's, and with the factor `M` the
    # mode is the strain times the distance.  At 0PN the amplitude of the (2,2) mode is 1,
    # so the mode is `-2Mνx√(16π/5)`.  The amplitude of the (2,1) mode begins at 0.5PN with
    # `(i/3) δ v`, where `δ` is the difference of the masses over `M`, so that mode is zero
    # at 0PN and is the factor times `(i/3) δ v` at 0.5PN.  This item checks these on
    # binaries with total masses 1 and 4, in four number types.  Each side is a product of
    # the same few numbers, so they agree to within `ϵ = 8eps(T)`, while a wrong sign, a
    # missing factor of `M`, or a wrong power of `v` would be wrong by a factor of order
    # one.
    using PostNewtonian: h, M, ν, x, v, δ

    for T ∈ number_types, (m₁, m₂) ∈ ((6//10, 4//10), (3, 1))
        ϵ = 8eps(T)
        binary = black_holes(T; M₁=m₁, M₂=m₂)
        factor = -2M(binary) * ν(binary) * x(binary) * √(16T(π) / 5)
        @test h[2, 2](binary, PNApproximation(0)) ≈ factor rtol = ϵ
        @test h[2, 1](binary, PNApproximation(0)) == 0
        @test h[2, 1](binary, PNApproximation(1//2)) ≈
            factor * im * δ(binary) * v(binary) / 3 rtol = ϵ
    end
end

@testitem "h[ℓ, -m] = (-1)^ℓ * h̄[ℓ, m]" setup = [VocabularySamples] begin
    # A binary whose spins are along the orbital angular velocity is symmetric under the
    # reflection through its orbital plane.  In the co-orbital frame, whose ẑ is normal to
    # that plane, it follows that `h[ℓ, -m] = (-1)^ℓ conj(h[ℓ, m])`, so a mode with `m = 0`
    # is real for even `ℓ` and imaginary for odd `ℓ`.  This item checks every mode through
    # `ℓ = 8` with every known term, on binaries with spins and with equal and unequal
    # masses, in `Float64` and `BigFloat`.  The two sides are the same numbers, combined in
    # the same way up to a conjugation and a sign, so they agree to within `ϵ = 8eps(T)`
    # relative to the mode.  A failure means that a mode with negative `m` is computed from
    # the wrong mode, or with the wrong sign.
    using PostNewtonian: h

    pn = PNApproximation()
    for T ∈ (Float64, BigFloat), (m₁, m₂) ∈ ((6//10, 4//10), (1//2, 1//2))
        ϵ = 8eps(T)
        binary = black_holes(T; M₁=m₁, M₂=m₂)
        for ℓ ∈ 2:8, m ∈ 0:ℓ
            @test h[ℓ, -m](binary, pn) ≈ (-1)^ℓ * conj(h[ℓ, m](binary, pn)) rtol = ϵ
        end
    end
end

@testitem "The modes are truncated at the order named `waveform`" setup = [
    VocabularySamples
] begin
    # The name `waveform` is declared for the order of the families `h`, the modes of the
    # strain, and `Ψ_M`, the modes of the supermomentum, and each mode has it, so they can
    # be truncated at an order of their own, as under
    # `PNApproximation((default=7//2, waveform=1))`, while the energy `ℰ` and the flux `ℱ`
    # are truncated at the order named `default`.  The amplitudes of Blanchet (2013) and
    # of Mitman et al. (2022) inside a mode are truncated at the order of the mode as well.
    # So each mode under that approximation must be exactly the mode at 1PN, and the
    # energy and the flux exactly those at 3.5PN, and every known term of the energy is
    # kept under an approximation that names only `waveform`.  A failure means that the
    # order that a caller chose for the waveform would also truncate the evolution, or
    # would not be applied to the modes.
    using PostNewtonian: h, Ψ_M, order_name, ℰ, ℱ

    for family ∈ (h, Ψ_M)
        @test order_name(family) === :waveform
        @test order_name(family[2, 2]) === :waveform
        @test order_name(family[8, -7]) === :waveform
    end

    split = PNApproximation((default=7//2, waveform=1))
    only_waveform = PNApproximation((waveform=2,))
    for T ∈ number_types
        binary = black_holes(T)
        for family ∈ (h, Ψ_M), (ℓ, m) ∈ ((2, 2), (2, 1), (2, -2), (3, 3), (4, 4), (2, 0))
            mode = family[ℓ, m]
            @test mode(binary, split) == mode(binary, PNApproximation(1))
            @test mode(binary, only_waveform) == mode(binary, PNApproximation(2))
        end
        @test h[2, 2](binary, split) != h[2, 2](binary, PNApproximation(7//2))
        @test Ψ_M[2, 0](binary, split) != Ψ_M[2, 0](binary, PNApproximation(7//2))
        for q ∈ (ℰ, ℱ)
            @test q(binary, split) == q(binary, PNApproximation(7//2))
            @test q(binary, only_waveform) == q(binary, PNApproximation())
        end
    end
end

@testitem "Every mode through ℓ = 10 is type-stable and does not allocate" setup = [
    Allocations
] begin
    # Every mode is evaluated at every step of a trajectory when a waveform is computed, so
    # a mode must be computed without allocating memory, and its type must be inferred by
    # the compiler, or each evaluation would be dispatched while the code runs.  This item
    # checks every mode through `ℓ = 10` on a precessing binary of black holes, whose
    # spins have every component, in `Float64` and `BigFloat`, and a few modes under two
    # more approximations.  The modes with `ℓ ≥ 7` and `m < 0` name another member of the
    # family, and before the methods of `named` were marked as a recursion that ends, the
    # compiler gave up on them and inferred `Any`.
    using PostNewtonian: h
    using Quaternionic: Rotor

    function precessing(T)
        return BBH(;
            M₁=T(6//10),
            M₂=T(4//10),
            χ⃗₁=T.((1//10, 2//10, 3//10)),
            χ⃗₂=T.((-2//10, 1//10, -1//10)),
            R=Rotor(T.((1, 2, 3, 4))...),
            v=T(1//4),
            Φ=one(T),
        )
    end
    for T ∈ (Float64, BigFloat)
        binary = precessing(T)
        for ℓ ∈ 2:10, m ∈ (-ℓ):ℓ
            @inferred h[ℓ, m](binary, PNApproximation())
            T === Float64 || continue
            @test allocations(h[ℓ, m], binary, PNApproximation()) == 0
        end
    end
    binary = precessing(Float64)
    for approximation ∈ (PNApproximation(7//2), PNApproximation((default=3, waveform=2)))
        for (ℓ, m) ∈ ((2, 2), (2, 1), (2, 0), (2, -2), (3, 3), (3, -1), (4, 0), (7, -5))
            @inferred h[ℓ, m](binary, approximation)
            @test allocations(h[ℓ, m], binary, approximation) == 0
        end
    end
end

@testitem "The modes from ℓ = 7 on are the leading terms of Eqs. (330)" setup = [
    VocabularySamples
] begin
    # From `ℓ = 7` on, the modes of Blanchet (2013) are the leading terms that its
    # Eqs. (330) give for any `ℓ` and `m ≠ 0`, whose factorials exceed a machine integer
    # from `ℓ = 10` on.  This item computes each mode with `m > 0` through `ℓ = 40` from the
    # printed equations, in `BigFloat`, with Julia's own factorials of `BigInt`s, and
    # compares `h[ℓ, m]` with it.  The longest product on either side is the factorial of
    # `2ℓ = 80`, whose 79 multiplications round by at most half a unit each, and the
    # factors of a mode add a few dozen roundings more, so the two agree to within
    # `ϵ = 256eps(T)`, in `BigFloat` and in `Float64`, where the coefficients are computed
    # when the code is compiled.  A wrong factorial or power would be wrong by a factor of
    # at least 2.  At `ℓ = 85`, factors such as `(ℓ + m)!` exceed the largest `Float64`, so
    # the (85, 84) mode raises an `OverflowError` in `Float64` and is right in `BigFloat`.
    using PostNewtonian: h, M₁, M₂, M, ν, x

    function printed(ℓ, m, binary)
        X₁′, X₂′ = big(M₁(binary) / M(binary)), big(M₂(binary) / M(binary))
        x′ = big(x(binary))
        σ(n) = X₂′^(n - 1) + (-1)^n * X₁′^(n - 1)
        f(n) = factorial(big(n))
        f₂(n) = n ≤ 0 ? big(1) : prod(big(n):-2:1)
        ℋ = if iseven(ℓ + m)
            (-1)^((ℓ - m + 2) ÷ 2) /
            (big(2)^(ℓ + 1) * f((ℓ + m) ÷ 2) * f((ℓ - m) ÷ 2) * f₂(2ℓ - 1)) *
            sqrt(
                5 * big(ℓ + 1) * (ℓ + 2) * f(ℓ + m) * f(ℓ - m) / (ℓ * (ℓ - 1) * (2ℓ + 1)),
            ) *
            σ(ℓ) *
            (im * big(m))^ℓ *
            x′^(big(ℓ) / 2 - 1)
        else
            (-1)^((ℓ - m - 1) ÷ 2) /
            (big(2)^(ℓ - 1) * f((ℓ + m - 1) ÷ 2) * f((ℓ - m - 1) ÷ 2) * f₂(2ℓ + 1)) *
            sqrt(
                5 * big(ℓ + 2) * (2ℓ + 1) * f(ℓ + m) * f(ℓ - m) / (ℓ * (ℓ - 1) * (ℓ + 1)),
            ) *
            σ(ℓ + 1) *
            im *
            (im * big(m))^ℓ *
            x′^((big(ℓ) - 1) / 2)
        end
        return -2big(M(binary)) * big(ν(binary)) * x′ * sqrt(16big(π) / 5) * ℋ
    end

    for T ∈ (Float64, BigFloat)
        ϵ = 256eps(T)
        binary = black_holes(T)
        for ℓ ∈ 7:40, m ∈ 1:ℓ
            @test h[ℓ, m](binary, PNApproximation()) ≈ printed(ℓ, m, binary) rtol = ϵ
        end
    end
    @test_throws OverflowError h[85, 84](black_holes(Float64), PNApproximation())
    ϵ = 256eps(BigFloat)
    binary = black_holes(BigFloat)
    @test h[85, 84](binary, PNApproximation()) ≈ printed(85, 84, binary) rtol = ϵ
end
