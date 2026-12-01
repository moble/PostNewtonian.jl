@testitem "Orbital evolution" begin
    using Random
    using Logging
    using Quaternionic
    using SciMLBase.ReturnCode: ReturnCode

    Random.seed!(1234)
    T = Float64
    M₁ = T(5//8)
    M₂ = T(3//8)
    χ⃗₁ = normalize(randn(QuatVec{T})) * rand(T(0):T(1 // 1_000_000):T(1))
    χ⃗₂ = normalize(randn(QuatVec{T})) * rand(T(0):T(1 // 1_000_000):T(1))
    Ωᵢ = T(1//64)
    Ω₁ = Ωᵢ / 2
    Ωₑ = 1
    Rᵢ = exp(normalize(randn(QuatVec{T})) * rand(T(0):T(1 // 1_000_000):T(1 // 1_000)))

    Mₜₒₜ = M₁ + M₂
    q = M₁ / M₂
    vᵢ = PostNewtonian.v(; Ω=Ωᵢ, M=M₁ + M₂)
    v₁ = PostNewtonian.v(; Ω=Ω₁, M=M₁ + M₂)
    vₑ = min(PostNewtonian.v(; Ω=Ωₑ, M=M₁ + M₂), 1)

    uᵢ = [M₁; M₂; vec(χ⃗₁); vec(χ⃗₂); components(Rᵢ); vᵢ; zero(T)]

    forwards_termination = (
        "Terminating forwards evolution because the PN parameter 𝑣 " *
        "has reached 𝑣ₑ=$(vₑ).  This is ideal."
    )
    backwards_termination = (
        "Terminating backwards evolution because the PN parameter 𝑣 " *
        "has reached 𝑣₁=$(v₁).  This is ideal."
    )

    # Check that the input pnsystem doesn't change during evolution
    pnsystem₁ = BBH(; M₁, M₂, χ⃗₁, χ⃗₂, R=Rᵢ, v=vᵢ)
    pnsystem₂ = deepcopy(pnsystem₁)
    inspiral = orbital_evolution(pnsystem₂)
    @test pnsystem₁.state == inspiral.u[1]
    @test pnsystem₁.state == pnsystem₂.state

    # Check for termination info
    sol1 = @test_logs (:info, forwards_termination) orbital_evolution(
        M₁, M₂, χ⃗₁, χ⃗₂, Ωᵢ, Rᵢ=Rᵢ, quiet=false
    )
    sol2 = @test_logs (:info, forwards_termination) (:info, backwards_termination) orbital_evolution(
        M₁, M₂, χ⃗₁, χ⃗₂, Ωᵢ, Ω₁=Ωᵢ / 2, Rᵢ=Rᵢ, quiet=false
    )

    # Check endpoint values
    @test sol1.retcode == ReturnCode.Terminated
    @test sol1[:v, 1] == vᵢ
    @test sol1[:, 1] ≈ uᵢ
    @test sol1[:v, end] ≈ vₑ

    @test sol2.retcode == ReturnCode.Terminated
    @test sol2[:v, 1] ≈ v₁
    iᵢ = argmin(abs.(sol2.t .- 0.0))  # Assuming uᵢ corresponds to t==0.0
    @test sol2[:, iᵢ] ≈ uᵢ
    @test sol2[:v, end] ≈ vₑ

    # Check various forms of interpolation with the forwards/backwards solution
    t = LinRange(sol1.t[1], sol1.t[2], 11)
    @test sol1(t[3]; idxs=(:v)) == sol2(t[3]; idxs=(:v))
    @test sol1(t; idxs=(:v)) == sol2(t; idxs=(:v))
    @test sol1(t[3]; idxs=7:13) == sol2(t[3]; idxs=7:13)
    @test sol1(t; idxs=7:13) == sol2(t; idxs=7:13)

    # Check that we can integrate orbital phase just as well
    sol3 = @test_logs min_level = Logging.Info orbital_evolution(
        M₁, M₂, χ⃗₁, χ⃗₂, Ωᵢ, Ω₁=Ωᵢ / 2, Rᵢ=Rᵢ, quiet=true
    )
    t₁, tₑ = extrema(sol3.t)
    t = sol2.t[t₁ .< sol2.t .< tₑ]
    @test sol2(t) ≈ sol3(t; idxs=1:length(sol3.u[1]))
    @test sol3(0.0; idxs=(:Φ)) ≈ 0.0  # Initial phase should be ≈0
    @test minimum(diff(sol3[:Φ])) > 0  # Ensure that the phase is strictly increasing

    # Ensure that non-precessing systems don't precess
    Rᵢ = Rotor(one(T))
    sol_np = orbital_evolution(
        M₁, M₂, QuatVec(0, 0, χ⃗₁.z), QuatVec(0, 0, χ⃗₂.z), Ωᵢ; Ω₁, Rᵢ, quiet=true
    )
    for c ∈ [:χ⃗₁ˣ, :χ⃗₁ʸ, :χ⃗₂ˣ, :χ⃗₂ʸ, :Rˣ, :Rʸ]
        @test all(sol_np[c] .== 0)
    end

    # Test that non-precessing rotors evolve like orbital phase
    sincosΦ = cat(map(Φ -> [sincos(Φ / 2)...], sol_np[:Φ])...; dims=2)
    Rwz = stack(sol_np[[:Rᶻ, :Rʷ], :])
    @test sincosΦ ≈ Rwz atol = √eps(T) rtol = √eps(T)

    # Just check that a few nice/random cases can be integrated
    orbital_evolution(superkick())
    orbital_evolution(hangup_kick())
    orbital_evolution(rand(BBH))
    orbital_evolution(rand(BHNS))
    orbital_evolution(rand(NSNS))
end

@testitem "orbital_evolution reads the saveat keyword" begin
    # The keyword arguments are keyed by `Symbol`s, but `orbital_evolution` looked for the
    # string "saveat", which is never a key.  So passing both `saves_per_orbit` and `saveat`
    # raised no error, and a vector of output times never shortened the time span of the
    # integration to its last element.
    M₁, M₂ = 0.4, 0.6
    χ⃗₁, χ⃗₂ = [0.0, 0.5, 0.8], [0.8, 0.0, 0.5]
    Ωᵢ = 0.01

    @test_throws ErrorException orbital_evolution(
        M₁, M₂, χ⃗₁, χ⃗₂, Ωᵢ; saves_per_orbit=3, saveat=1.0
    )

    saveat = collect(0.0:100.0:5000.0)
    inspiral = orbital_evolution(M₁, M₂, χ⃗₁, χ⃗₂, Ωᵢ; saveat)
    @test inspiral.t == saveat
    @test inspiral.prob.tspan[2] == saveat[end]

    # `GWFrames.PNWaveform` passes an empty `saveat` to mean "save every step", which the
    # ODE solver accepts, so it must leave the time span alone and give the same evolution.
    # The type of `saveat` is part of the type of the solver's integrator, so the right-hand
    # side is compiled into a different specialization of the solver, and on Julia 1.12 the
    # two round differently.  The solver's steps then drift apart, by as much as 2e-7 of the
    # whole time span, so the solutions are compared at common times instead, where they
    # agree to about 4e-13.
    with_empty = orbital_evolution(M₁, M₂, χ⃗₁, χ⃗₂, Ωᵢ; saveat=[])
    without = orbital_evolution(M₁, M₂, χ⃗₁, χ⃗₂, Ωᵢ)
    @test with_empty.prob.tspan == without.prob.tspan
    tₑ = min(with_empty.t[end], without.t[end])
    @test all(isapprox(with_empty(t), without(t); rtol=1e-10) for t ∈ range(0, tₑ, 1000))
end

@testitem "A combined evolution interpolates before its initial time" begin
    # An evolution with `Ω₁` is made of a backward and a forward solution.  For a single
    # time before the initial time, the interpolation used the forward solution, so
    # `inspiral(t)` disagreed with `inspiral([t])`, which was right; the values were
    # extrapolated from the forward solution, as large as 1e31 in the reference inspiral.
    M₁, M₂ = 0.8, 0.2
    χ⃗₁, χ⃗₂ = [0.1, 0.2, 0.3], [0.6, 0.4, 0.1]
    Ωᵢ = PostNewtonian.Ω(; v=0.3, M=M₁ + M₂)
    inspiral = orbital_evolution(M₁, M₂, χ⃗₁, χ⃗₂, Ωᵢ; Ω₁=Ωᵢ / 2)
    for t ∈ (inspiral.t[1], inspiral.t[1] / 3, inspiral.t[2] / 7, 10.0, inspiral.t[end])
        @test inspiral(t) ≈ inspiral([t])[1] rtol = 1e-14
    end
    # At the stored times, the interpolation reproduces the stored states.
    for i ∈ (1, 5, length(inspiral.t) ÷ 2)
        @test inspiral(inspiral.t[i]) ≈ inspiral.u[i] rtol = 1e-12
    end
end

@testitem "The right-hand side sets every entry of its output" begin
    # The state of a `BHNS` or `NSNS` also holds its tidal-coupling parameters, which the
    # right-hand side never set, so their entries of `u̇` kept whatever was in memory.
    # `orbital_evolution` checks the right-hand side for NaNs on a vector made with
    # `similar`, so it sometimes failed with "Found NaN" for no reason; about one random
    # `NSNS` in twenty did.  Here `u̇` starts as NaNs, so any entry that is not set stays
    # NaN, and the derivatives of the tidal-coupling parameters must be exactly zero.
    using Random: Xoshiro
    rng = Xoshiro(97)
    P = PostNewtonian
    for PN ∈ (BBH, BHNS, NSNS), RHS! ∈ (P.TaylorT1!, P.TaylorT4!, P.TaylorT5!)
        for _ ∈ 1:10
            s = rand(rng, PN)
            u̇ = fill(NaN, length(s.state))
            RHS!(u̇, copy(s.state), s, 0.0)
            @test !any(isnan, u̇)
            for Λ ∈ intersect((:Λ₁, :Λ₂), P.symbols(PN))
                @test u̇[P.symbol_index(PN, Λ)] == 0
            end
        end
    end
end
