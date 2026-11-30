# Multiplying every mass by σ must multiply every time by σ, divide every frequency by σ,
# and change nothing else (see `docs/src/interface/units.md`).  The other tests use a total
# mass of 1, where a quantity with the wrong dimensions cannot be noticed, so these tests
# vary the total mass over many orders of magnitude.

@testitem "fISCO scales as 1/M" begin
    using PostNewtonian: fISCO, ΩISCO

    # A frequency must scale exactly as 1/M.  The powers of 2 make the rescaling exact in
    # floating point; 1/7 and 7 test it with rounding.  The old denominator, (6M)^(3/2),
    # failed this by a factor of σ^(1/2), which is 3.4 at σ = 7.
    for q ∈ (1.0, 0.5, 0.1, 4.0), σ ∈ (2.0^-12, 1 / 7, 1.0, 7.0, 2.0^33)
        @test fISCO(q, σ) * σ ≈ fISCO(q, 1.0) rtol = 4eps()
        @test ΩISCO(q, σ) * σ ≈ ΩISCO(q, 1.0) rtol = 4eps()
    end

    # Table 1 of Hanna et al. (2008), arXiv:0801.4297, gives the frequency in kHz for six
    # binaries, with q and the total mass in solar masses.  The formula reproduces all six to
    # within 0.75%; the residual is the same sign for all, as from rounding or a slightly
    # different solar mass in the paper.  A mistake in the dimensions would be wrong by many
    # orders of magnitude.
    M☉ = 4.925490947641267e-6  # G M☉ / c³ in seconds
    for (q, M, f) ∈ (
        (0.327, 5.277, 1.38),
        (0.327, 5.244, 1.39),
        (0.328, 5.311, 1.37),
        (0.392, 4.623, 1.65),
        (0.392, 4.594, 1.66),
        (0.281, 5.929, 1.18),
    )
        @test fISCO(q, M * M☉) / 1000 ≈ f rtol = 0.01
    end
end

@testitem "orbital_evolution does not depend on the unit of mass" begin
    # Rescaling the masses by a power of 2, and the frequency and the first time step
    # inversely, should rescale every step of the evolution exactly, because multiplying by
    # a power of 2 is exact in floating point.  The first step is given here, because the
    # one that the ODE solver chose by itself did not scale; the default first step now does
    # (see the test of it below).  With the old tolerance on
    # the masses, eps(M₁ + M₂)^(11/16), the steps departed from those at σ = 1 at step 381
    # for σ = 2⁻¹² and at step 486 for σ = 2³³, of 518.
    M₁, M₂ = 0.4, 0.6
    χ⃗₁, χ⃗₂ = [0.0, 0.5, 0.8], [0.8, 0.0, 0.5]
    Ωᵢ = 0.01
    evolve(σ) = orbital_evolution(M₁ * σ, M₂ * σ, χ⃗₁, χ⃗₂, Ωᵢ / σ; dt=10σ)
    reference = evolve(1.0)
    for σ ∈ (2.0^-12, 2.0^33)
        rescaled = evolve(σ)
        @test length(rescaled.t) == length(reference.t)
        @test rescaled.t ./ σ == reference.t
        @test rescaled[:M₁] ./ σ == reference[:M₁]
        @test rescaled[:v] == reference[:v]
    end
end

@testitem "orbital_evolution runs to completion at very small total masses" begin
    # Below a total mass of about 2⁻²⁴, the old threshold of `dtmin_terminator`, which was
    # √eps in whatever unit the masses used, stopped the evolution early; at 2⁻³⁶ the
    # backward evolution stopped as well, and raised an error.  With the threshold
    # proportional to the total mass, the evolution, forward and backward, rescales exactly.
    M₁, M₂ = 0.4, 0.6
    χ⃗₁, χ⃗₂ = [0.0, 0.5, 0.8], [0.8, 0.0, 0.5]
    Ωᵢ = 0.01
    function evolve(σ)
        return orbital_evolution(
            M₁ * σ, M₂ * σ, χ⃗₁, χ⃗₂, Ωᵢ / σ; Ω₁=Ωᵢ / (2σ), dt=10σ, quiet=true
        )
    end
    reference = evolve(1.0)
    for σ ∈ (2.0^-24, 2.0^-36)
        rescaled = evolve(σ)
        @test rescaled.t ./ σ == reference.t
        @test rescaled[:v] == reference[:v]
    end
end

@testitem "orbital_evolution rescales exactly with its default first step" begin
    # The ODE solver's own first step has absolute floors, so it does not scale with the
    # total mass: it was 0.073 M at a total mass of 1, but 3e-7 M at 2²⁰ and 9e-11 M at
    # 1e10.  At 1e10 that fell below the threshold of `dtmin_terminator`, √eps M, and the
    # evolution stopped after one step.  The default first step is now a hundredth of the
    # initial orbital period, so an evolution with no `dt` given rescales exactly.
    M₁, M₂ = 0.4, 0.6
    χ⃗₁, χ⃗₂ = [0.0, 0.5, 0.8], [0.8, 0.0, 0.5]
    Ωᵢ = 0.01
    evolve(σ) = orbital_evolution(M₁ * σ, M₂ * σ, χ⃗₁, χ⃗₂, Ωᵢ / σ; Ω₁=Ωᵢ / (2σ))
    reference = evolve(1.0)
    for σ ∈ (2.0^-30, 2.0^20, 2.0^40)
        rescaled = evolve(σ)
        @test rescaled.t ./ σ == reference.t
        @test rescaled[:v] == reference[:v]
    end
    # A total mass that is not a power of 2, as in the first example on the page about
    # units, rescales up to rounding.  The comparison stops at v = 0.4, because in the last
    # few steps before v = 1, where PN has broken down, the rounding grows to 2e-10.
    σ = 1e10
    rescaled = evolve(σ)
    @test length(rescaled.t) == length(reference.t)
    early = reference[:v] .< 0.4
    @test rescaled(reference.t[early] .* σ; idxs=:v) ≈ reference[:v][early] rtol = 1e-12
end

@testitem "up_down_instability returns frequencies that scale as 1/M" begin
    # `up_down_instability` returned (M/r)^(3/2), the dimensionless product of the total
    # mass and the frequency, where a frequency is √(M/r³), and then clamped it to an
    # interval with dimensions.  For these parameters it returned (0.0158, 0.558) at every
    # scale from σ = 1/4 to 1, and clamped the second value at σ = 2 and 4.  The clamp is
    # 1/M, which scales in the same way, and both values are below it, so each value must
    # scale exactly as 1/σ.
    using Quaternionic: QuatVec, Rotor
    function Ω₊Ω₋(σ)
        pnsystem = BBH(;
            M₁=0.6σ, M₂=0.4σ, χ⃗₁=QuatVec(0, 0, 0.8), χ⃗₂=QuatVec(0, 0, -0.1), v=0.1
        )
        return up_down_instability(pnsystem)
    end
    Ω₊¹, Ω₋¹ = Ω₊Ω₋(1.0)
    @test Ω₋¹ < PostNewtonian.Ω(; v=1, M=1.0)
    for σ ∈ (1 / 4, 1 / 2, 2.0, 4.0, 2.0^-30, 2.0^30)
        Ω₊, Ω₋ = Ω₊Ω₋(σ)
        @test Ω₊ * σ ≈ Ω₊¹ rtol = 4eps()
        @test Ω₋ * σ ≈ Ω₋¹ rtol = 4eps()
    end
end
