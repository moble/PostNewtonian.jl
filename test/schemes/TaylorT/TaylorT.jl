@testitem "TaylorT1 at 0PN gives the rates of the Newtonian chirp" setup = [
    VocabularySamples
] begin
    # At 0PN the binding energy is `ℰ = -μv²/2` and the flux is `ℱ = (32/5) ν² v¹⁰`, with
    # `G = c = 1`, where `μ = νM` is the reduced mass and `ν` the reduced mass ratio, and
    # the rates at which the horizons absorb energy begin at 2.5PN, so the rate of `v` under
    # TaylorT1 is `-ℱ/ℰ′ = (32/5) ν v⁹ / M`.  The phase advances at the frequency `Ω`, so
    # `Φ̇ = Ω = v³/M`, and the masses are constant.  These are the rates of the Newtonian
    # chirp.  The rates `χ⃗̇ₐ₁` and `χ⃗̇ₐ₂` at which absorption changes the spins are not
    # placed relative to another series, so they are present at 0PN, and the rates of the
    # spins along `ℓ̂` are their components along `ℓ̂`.  This item checks the tangent of
    # TaylorT1 at 0PN against them, on binaries with equal and unequal masses, total masses
    # of 1 and 4, and with and without spins and the bodies of `BBH`, in four number types.
    # The rates of the masses must be exactly zero, and those of the spins equal to the
    # components of the absorption.  Each other rate is a product of a few numbers on both
    # sides, so they agree to within `ϵ = 8eps(T)`, and a wrong power of `v` or of a mass,
    # or a wrong factor, would be wrong by a factor of order one.  A caller's dual numbers
    # pass through the tangent, and the derivative of `v̇` by `v` is `9v̇/v`, also to within
    # `ϵ`.
    using PostNewtonian: tangent, approximation, M, ν, v, ℓ̂, χ⃗̇ₐ₁, χ⃗̇ₐ₂
    using ForwardDiff: derivative
    using LinearAlgebra: ⋅

    newtonian = TaylorT1(PNApproximation(0))
    for T ∈ number_types
        ϵ = 8eps(T)
        binaries = (
            black_holes(T),
            black_holes(T; M₁=3, M₂=1, χ₁ˡ=-9//10, χ₂ˡ=1//2, v=1//5),
            black_holes(T; M₁=1//2, M₂=1//2, χ₁ˡ=0, χ₂ˡ=0, v=3//10),
        )
        for binary ∈ binaries
            rates = tangent(binary, newtonian)
            @test rates.M₁ == rates.M₂ == 0
            @test rates.χ₁ˡ == χ⃗̇ₐ₁(binary, approximation(newtonian)) ⋅ ℓ̂(binary)
            @test rates.χ₂ˡ == χ⃗̇ₐ₂(binary, approximation(newtonian)) ⋅ ℓ̂(binary)
            @test rates.v ≈ 32ν(binary) * v(binary)^9 / (5M(binary)) rtol = ϵ
            @test rates.Φ ≈ v(binary)^3 / M(binary) rtol = ϵ
        end
    end

    ϵ = 8eps()
    at(u) = BBH(Quasicircular(promote(0.6, 0.4, 0.3, -0.2, u, 1.0)...))
    rate(u) = tangent(at(u), newtonian).v
    @test derivative(rate, 0.25) ≈ 9rate(0.25) / 0.25 rtol = ϵ
end

@testitem "The TaylorT1 tangent is -(ℱ + Ṁ₁ + Ṁ₂)/ℰ′ for v and Ω for Φ" setup = [
    VocabularySamples, Allocations
] begin
    # Under TaylorT1 the rate of `v` is the ratio `-(ℱ + Ṁ₁ + Ṁ₂)/ℰ′` of the values of the
    # flux `ℱ`, the rates `Ṁ₁` and `Ṁ₂` at which the horizons absorb energy, and `ℰ′`, the
    # derivative of the binding energy by `v`, each truncated under the approximation of the
    # scheme.  The rate of `Φ` is the frequency `Ω`, half the frequency of the (2,2) mode,
    # the rates of the masses are `Ṁ₁` and `Ṁ₂`, and those of the spins along `ℓ̂` are the
    # components along `ℓ̂` of `χ⃗̇ₐ₁` and `χ⃗̇ₐ₂`, the rates at which absorption changes
    # the spins.  This item compares the tangent with each of these, evaluated directly, at
    # every order from 0PN through 4.5PN in steps of 0.5PN and with every known term, on
    # binary black holes with and without spins, in four number types.  The tangent combines
    # the same values, so the two agree to within `ϵ = 8eps(T)`, while a rate taken at
    # another order, or from another quantity, would differ by a power of `v` at least.  The
    # tangent is computed at every step of an evolution, so it must not allocate memory.
    using PostNewtonian: tangent, ℱ, ℰ′, Ṁ₁, Ṁ₂, Ω, ℓ̂, χ⃗̇ₐ₁, χ⃗̇ₐ₂
    using LinearAlgebra: ⋅

    orders = (0:(1 // 2):(9 // 2)..., nothing)
    for T ∈ number_types, order ∈ orders
        ϵ = 8eps(T)
        approximation = order === nothing ? PNApproximation() : PNApproximation(order)
        scheme = TaylorT1(approximation)
        for binary ∈ (black_holes(T), black_holes(T; M₁=1//2, M₂=1//2, χ₁ˡ=0, χ₂ˡ=0))
            rates = tangent(binary, scheme)
            @test rates.M₁ == Ṁ₁(binary, approximation)
            @test rates.M₂ == Ṁ₂(binary, approximation)
            @test rates.χ₁ˡ == χ⃗̇ₐ₁(binary, approximation) ⋅ ℓ̂(binary)
            @test rates.χ₂ˡ == χ⃗̇ₐ₂(binary, approximation) ⋅ ℓ̂(binary)
            absorbed = Ṁ₁(binary, approximation) + Ṁ₂(binary, approximation)
            ratio = -(ℱ(binary, approximation) + absorbed) / ℰ′(binary, approximation)
            @test rates.v ≈ ratio rtol = ϵ
            @test rates.Φ ≈ Ω(binary, approximation) rtol = ϵ
            T === Float64 && @test allocations(tangent, binary, scheme) == 0
        end
    end
end
