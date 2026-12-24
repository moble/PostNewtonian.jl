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

@testsnippet PrecessingBinaries begin
    # Binaries of two black holes whose spins precess, for the tests of the tangents of the
    # TaylorT schemes.  The spins point in general directions, and the frame is rotated.
    # `precessing(T)` is one such binary in the number type `T`, and `scale` multiplies its
    # stored quaternion, which stands for the same rotor at any norm.
    using PostNewtonian: Quasispherical
    using Quaternionic: Rotor

    function precessing(T=Float64; scale=1, v=1//4)
        spins = (1//10, 2//10, 3//10, -2//10, 1//10, 4//10)
        R = Rotor(T.((1, 2, 3, 4))...)
        rotor = T(scale) .* (R.w, R.x, R.y, R.z)
        return BBH(
            Quasispherical(T(6//10), T(4//10), T.(spins)..., rotor..., T(v), T(3//10))
        )
    end
end

@testitem "The tangent of a precessing binary turns its spins and its frame" setup = [
    PrecessingBinaries, Allocations
] begin
    # Under a TaylorT scheme, the frame of a precessing binary, whose rotor is `R`, turns at
    # the angular velocity `Ω⃗ = Ω⃗ₚ + Ω ℓ̂`: the precession of `ℓ̂` plus the orbital motion
    # about it.  Each spin turns at its own rate, `Ω⃗ᵪ₁` or `Ω⃗ᵪ₂`, and changes at the rate of
    # absorption, `χ⃗̇ₐ₁` or `χ⃗̇ₐ₂`.  The state stores a quaternion `q` that may drift from
    # a unit norm, and `R = q/|q|`.  If `q̇` is the rate of `q` in the tangent, the frame
    # turns at the vector part of `2 q̇ q̄/|q|²`, and the scalar part is twice the relative
    # rate of `|q|`, which must be zero.  This item recovers the angular velocity from the
    # tangent in that way and compares it with `Ω⃗ₚ + Ω ℓ̂`, for quaternions of norm 1 and 2,
    # and compares the rates of the spins with their formulas, the masses' with `Ṁ₁` and
    # `Ṁ₂`, that of `v` with the scheme's, and that of `Φ` with `Ω`, for the three schemes
    # in three number types.  Each is a sum of a few products, so they agree to
    # `ϵ = 16eps(T)` of the largest term.  The precession `Ω⃗ₚ` is about 1% of `Ω` here, so
    # leaving it out fails by about 1e12 tolerances in `Float64`, and a tangent without the
    # factor `|q|` would turn the frame of the second quaternion at half the rate.  The
    # tangent is computed at every stage of every step, so it must not allocate memory.
    using DoubleFloats: Double64
    using LinearAlgebra: ×
    using PostNewtonian: tangent, v̇ₜ, TaylorT4, TaylorT5, M₁, M₂, Ṁ₁, Ṁ₂, Ω, Ω⃗ₚ, ℓ̂
    using PostNewtonian: χ⃗₁, χ⃗₂, Ω⃗ᵪ₁, Ω⃗ᵪ₂, χ⃗̇ₐ₁, χ⃗̇ₐ₂
    using Quaternionic: Quaternion, QuatVec

    approximations = (PNApproximation(0), PNApproximation(7//2), PNApproximation())
    for T ∈ (Float64, Double64, BigFloat), a ∈ approximations, scale ∈ (1, 2)
        ϵ = 16eps(T)
        b = precessing(T; scale)
        for scheme ∈ (TaylorT1(a), TaylorT4(a), TaylorT5(a))
            rates = tangent(b, scheme)
            q = Quaternion(b.state.Rʷ, b.state.Rˣ, b.state.Rʸ, b.state.Rᶻ)
            q̇ = Quaternion(rates.Rʷ, rates.Rˣ, rates.Rʸ, rates.Rᶻ)
            turning = 2q̇ * conj(q) / abs2(q)
            @test abs(q) ≈ scale rtol = ϵ
            @test QuatVec(turning) ≈ Ω⃗ₚ(b, a) + Ω(b, a) * ℓ̂(b) rtol = ϵ
            @test abs(turning.w) ≤ ϵ * Ω(b, a)

            χ̇₁ = QuatVec(rates.χ₁ˣ, rates.χ₁ʸ, rates.χ₁ᶻ)
            χ̇₂ = QuatVec(rates.χ₂ˣ, rates.χ₂ʸ, rates.χ₂ᶻ)
            @test χ̇₁ ≈ Ω⃗ᵪ₁(b, a) × χ⃗₁(b) + χ⃗̇ₐ₁(b, a) rtol = ϵ
            @test χ̇₂ ≈ Ω⃗ᵪ₂(b, a) × χ⃗₂(b) + χ⃗̇ₐ₂(b, a) rtol = ϵ
            @test (rates.M₁, rates.M₂) == (Ṁ₁(b, a), Ṁ₂(b, a))
            @test rates.v == v̇ₜ(scheme)(b, a)
            @test rates.Φ == Ω(b, a)
            T === Float64 && @test allocations(tangent, b, scheme) == 0
        end
        @test abs(Ω⃗ₚ(b, a)) > 1e-2 * Ω(b, a)
    end
end

@testitem "Derivatives pass through the tangent of a precessing binary" setup = [
    PrecessingBinaries
] begin
    # The precession of a binary depends on the separation `r`, which is the solution of an
    # equation, found by iteration, and the tangent replaces `r` by that solution in the
    # rates of precession.  A caller's dual numbers must pass through both.  This item
    # compares the derivative by `v` of every rate in the tangent of TaylorT1, taken with
    # ForwardDiff, with a central difference in `BigFloat` with the step `h = 1e-20`, whose
    # error is about `h²` of the derivative times a factor of order 100, and whose
    # rounding is about 1e-57.  So the two agree to 1e-35 of each derivative, while a
    # derivative that treats `r` as constant would be wrong in the rates of the spins and of
    # the rotor by between 0.2% and 40%.
    using PostNewtonian: tangent
    using ForwardDiff: derivative

    a = PNApproximation(7//2)
    rates(v) = collect(tangent(precessing(typeof(v); v), TaylorT1(a)))
    v₀, h = big(1) / 4, big"1e-20"
    exact = derivative(rates, v₀)
    difference = (rates(v₀ + h) - rates(v₀ - h)) / 2h
    @test length(exact) == 14 && all(!iszero, exact)
    for (one, other) ∈ zip(exact, difference)
        @test one ≈ other rtol = 1e-35
    end
end

@testitem "A separation that is given to a tangent is used as given" setup = [
    PrecessingBinaries
] begin
    # The three rates of precession in the tangent of a precessing binary depend on the
    # separation `r`.  The tangent solves for it, and evaluates the three with that value,
    # through an approximation that replaces `r`; if the caller's approximation already
    # replaces `r`, that value is used instead.  So if the solution itself is given, the
    # tangent must be the same, bit for bit.  With twice the solution given, the rates of
    # the spins less the absorption must be `Ω⃗ᵪ₁ × χ⃗₁` and `Ω⃗ᵪ₂ × χ⃗₂` at that
    # separation, to `ϵ = 16eps()`, and the rate of `v`, which doesn't depend on `r`, must
    # not change.  Doubling `r` changes the rate of `χ₁ˣ` by about 8%, and those of the
    # other components of the spins by 1% to 26%, so a tangent that ignored the caller's
    # value would fail by many orders of magnitude.  That the tangent solves for `r` only
    # once is a matter of its cost, which isn't tested.
    using LinearAlgebra: ×
    using PostNewtonian: tangent, r, χ⃗₁, χ⃗₂, Ω⃗ᵪ₁, Ω⃗ᵪ₂, χ⃗̇ₐ₁, χ⃗̇ₐ₂
    using Quaternionic: QuatVec

    ϵ = 16eps()
    b = precessing()
    # At 0PN the rates of the spins don't contain `r`.
    for order ∈ (1, 7//2, 6)
        a = PNApproximation(order)
        rates = tangent(b, TaylorT1(a))
        @test rates === tangent(b, TaylorT1(PNApproximation(order, r => r(b, a))))

        doubled = PNApproximation(order, r => 2r(b, a))
        far = tangent(b, TaylorT1(doubled))
        χ̇₁ = QuatVec(far.χ₁ˣ, far.χ₁ʸ, far.χ₁ᶻ) - χ⃗̇ₐ₁(b, doubled)
        χ̇₂ = QuatVec(far.χ₂ˣ, far.χ₂ʸ, far.χ₂ᶻ) - χ⃗̇ₐ₂(b, doubled)
        @test χ̇₁ ≈ Ω⃗ᵪ₁(b, doubled) × χ⃗₁(b) rtol = ϵ
        @test χ̇₂ ≈ Ω⃗ᵪ₂(b, doubled) × χ⃗₂(b) rtol = ϵ
        @test far.v == rates.v
        @test abs(far.χ₁ˣ - rates.χ₁ˣ) > 1e-2 * abs(rates.χ₁ˣ)
    end
end

@testitem "A binary with aligned spins has the same tangent in both states" begin
    # A binary whose spins lie along `ℓ̂` can be stored as `Quasicircular`, with the
    # components of the spins along `ℓ̂`, or as `Quasispherical`, with whole vectors.  The
    # tangent of the first is written without the precession, which vanishes for such a
    # binary, so the two must describe the same motion.  This item compares them for each of
    # the three schemes, at 0PN, at 3.5PN, and with every known term, in three number types,
    # with `ℓ̂` along ẑ and along a general direction.  The rates of the masses, `v`, and
    # `Φ` must agree to `ϵ = 8eps(T)`.  The rate of each spin must be the rate of its
    # component along `ℓ̂` in that direction, and the frame must turn at `Ω ℓ̂`.  The
    # direction `ℓ̂` has a rounding of its own, so a spin along it seems to precess by about
    # `ϵ` times the rate of precession times the spin, and the spins are compared to that.
    # It is less than 1e-9 of the rate of absorption in `Float64`, so an error of that size
    # in the absorption, or a precession of 1e-16 of `Ω`, would be detected.
    using DoubleFloats: Double64
    using PostNewtonian: tangent, Quasispherical, TaylorT4, TaylorT5, R, Ω, Ω⃗ᵪ₁, Ω⃗ᵪ₂, ℓ̂
    using Quaternionic: Quaternion, QuatVec, Rotor

    approximations = (PNApproximation(0), PNApproximation(7//2), PNApproximation())
    for T ∈ (Float64, Double64, BigFloat),
        turned ∈ (Rotor(one(T)), Rotor(T.((1, 2, 3, 4))...))

        ϵ = 8eps(T)
        M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ = T.((6//10, 4//10, 3//10, -1//5, 1//4, 1))
        aligned = BBH(Quasicircular(M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ))
        axis = turned(ℓ̂(aligned))
        whole = BBH(
            Quasispherical(;
                M₁, M₂, χ⃗₁=χ₁ˡ * axis, χ⃗₂=χ₂ˡ * axis, R=turned * R(aligned), v, Φ
            ),
        )
        for a ∈ approximations, scheme ∈ (TaylorT1(a), TaylorT4(a), TaylorT5(a))
            one, other = tangent(aligned, scheme), tangent(whole, scheme)
            @test [other.M₁, other.M₂] ≈ [one.M₁, one.M₂] rtol = ϵ
            @test other.v ≈ one.v rtol = ϵ
            @test other.Φ ≈ one.Φ rtol = ϵ
            χ̇₁ = QuatVec(other.χ₁ˣ, other.χ₁ʸ, other.χ₁ᶻ)
            χ̇₂ = QuatVec(other.χ₂ˣ, other.χ₂ʸ, other.χ₂ᶻ)
            @test χ̇₁ ≈ one.χ₁ˡ * axis atol = ϵ * abs(χ₁ˡ) * abs(Ω⃗ᵪ₁(whole, a))
            @test χ̇₂ ≈ one.χ₂ˡ * axis atol = ϵ * abs(χ₂ˡ) * abs(Ω⃗ᵪ₂(whole, a))
            q̇ = Quaternion(other.Rʷ, other.Rˣ, other.Rʸ, other.Rᶻ)
            @test q̇ ≈ Ω(whole, a) * axis * R(whole) / 2 rtol = ϵ
        end
    end
end

@testitem "The TaylorT schemes refuse a binary with a neutron star" setup = [
    VocabularySamples, PrecessingBinaries
] begin
    # The absorption at the horizons is in every tangent of the TaylorT schemes, and the
    # package has its rates, from Alvi (2001), only for a binary of two black holes, so one
    # with a neutron star can't be evolved yet.  This item checks that the tangent of each
    # scheme, at 0PN, at 3.5PN, and with every known term, refuses a black hole with a
    # neutron star, two neutron stars, and a binary without bodies, in both states, with an
    # `ArgumentError`, and that an evolution of each raises the same error.  The message
    # must mention the absorption, the type of the binary, and the places where the
    # documentation explains it.  The rates of `v` by themselves refuse such a binary as
    # outside the domain of a formula.  A failure means that a neutron star would be evolved
    # with the absorption of a black hole, or that the caller wouldn't be told why it can't
    # be.
    using PostNewtonian: BHNS, NSNS, NeutronStar, IncompatibleBinary
    using PostNewtonian: tangent, v̇ₜ, TaylorT4, TaylorT5

    star = NeutronStar(400, 6, 12)
    states = (sample().state, precessing().state)
    refused = [
        make(state) for state ∈ states for
        make ∈ (s -> BHNS(s, star), s -> NSNS(s, star, star), Binary)
    ]
    message(f) =
        try
            f()
        catch exception
            sprint(showerror, exception)
        end
    for a ∈ (PNApproximation(0), PNApproximation(7//2), PNApproximation())
        for scheme ∈ (TaylorT1(a), TaylorT4(a), TaylorT5(a)), binary ∈ refused
            @test_throws ArgumentError tangent(binary, scheme)
            @test_throws IncompatibleBinary v̇ₜ(scheme)(binary, a)
            text = message(() -> tangent(binary, scheme))
            @test message(() -> orbital_evolution(binary, scheme)) == text
            for part ∈ (
                "includes the absorption at the horizons",
                "Binary: `$(typeof(binary))`",
                "See the docstring of `TaylorT`",
                "\"How a binary is\nevolved\" in the Design section",
            )
                @test occursin(part, text)
            end
        end
    end
end
