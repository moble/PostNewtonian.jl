@testitem "Each co-orbital mode is h[ℓ, m] at each step" setup = [ShortEvolutions] begin
    # `coorbital_waveform(trajectory)` evaluates the modes of the strain `h` in the
    # co-orbital frame at each step of the trajectory, under the approximation of the
    # trajectory, so its mode `(2, 2)` must be `h[2, 2](trajectory)`, and every other mode
    # `h[ℓ, m]` at each step.  Both sides evaluate the same formula on the same binaries,
    # so they must agree exactly.  This item checks that for the default range of `ℓ`,
    # from 2 through 8, and for `ℓₘₐₓ = 2`, and that the modes are truncated at the order
    # named `waveform` when the approximation of the evolution gives one.  A failure means
    # that the waveform would not be the modes of the binary along its trajectory, or would
    # be truncated at the order of the evolution instead of its own.
    using PostNewtonian: approximation, h, Ω

    evolution = short_evolution()
    @test coorbital_waveform(evolution; ℓₘₐₓ=2)[2, 2] == h[2, 2](evolution)
    waveform = coorbital_waveform(evolution)
    @test (waveform.ℓₘᵢₙ, waveform.ℓₘₐₓ) == (2, 8)
    a = approximation(evolution)
    for ℓ ∈ 2:8, m ∈ (-ℓ):ℓ
        @test waveform[ℓ, m] == [h[ℓ, m](binary, a) for binary ∈ evolution]
    end

    split = PNApproximation((default=7//2, waveform=1))
    evolution = orbital_evolution(at(1//5), TaylorT1(split); Ωₗ=Ω(at(2//5)))
    waveform = coorbital_waveform(evolution; ℓₘₐₓ=3)
    for (ℓ, m) ∈ ((2, 2), (2, 1), (3, 3), (3, -2))
        @test waveform[ℓ, m] == [h[ℓ, m](binary, PNApproximation(1)) for binary ∈ evolution]
    end
end

@testitem "Co-orbital modes are made at the steps or at given times" setup = [
    ShortEvolutions
] begin
    # Without `times`, `coorbital_waveform` evaluates the modes at the steps of the
    # trajectory, and with `times`, at the binaries that the trajectory gives at those
    # times, from the solver's dense output.  A trajectory that is a set of steps gives the
    # same waveform as the evolution that it came from, and it can be evaluated only at its
    # own times.  The modes with `ℓ < 2` are zero for any range of `ℓ`, and the number type
    # of the waveform is that of the trajectory.  This item checks each of these exactly,
    # including a `BigFloat` trajectory made from the steps of the evolution.  A failure
    # means that a waveform would be computed at times other than those asked for.
    using PostNewtonian: Sampled, approximation, h, numbertype, scheme, states, times
    using PostNewtonian: trajectory, Trajectory

    evolution = short_evolution()
    chosen = range(times(evolution)[1], times(evolution)[end]; length=7)
    waveform = coorbital_waveform(evolution; times=chosen, ℓₘₐₓ=3)
    @test times(waveform) == collect(chosen)
    @test collect(trajectory(waveform)) == collect(evolution(chosen))
    @test waveform[3, -1] ==
        [h[3, -1](evolution(t), approximation(evolution)) for t ∈ chosen]

    steps = evolution[:]
    @test coorbital_waveform(steps; ℓₘₐₓ=3).modes ==
        coorbital_waveform(evolution; ℓₘₐₓ=3).modes
    @test coorbital_waveform(steps; times=times(steps)[2:3], ℓₘₐₓ=2).modes ==
        coorbital_waveform(evolution; ℓₘₐₓ=2).modes[:, 2:3]
    @test_throws ArgumentError coorbital_waveform(steps; times=[sum(times(steps)[1:2]) / 2])

    low = coorbital_waveform(evolution; ℓₘᵢₙ=0, ℓₘₐₓ=2)
    @test all(iszero, low.modes[1:4, :])
    @test low[2, 2] == coorbital_waveform(evolution; ℓₘₐₓ=2)[2, 2]

    precise_states = [big.(state) for state ∈ states(evolution)[1:3]]
    precise_steps = Sampled(big.(times(evolution)[1:3]), precise_states)
    precise = Trajectory(scheme(evolution), evolution[1].parameters, precise_steps)
    waveform = coorbital_waveform(precise; ℓₘₐₓ=2)
    @test numbertype(waveform) === BigFloat
    @test waveform.modes isa Matrix{Complex{BigFloat}}
    @test waveform[2, 2] == h[2, 2](precise)
end
