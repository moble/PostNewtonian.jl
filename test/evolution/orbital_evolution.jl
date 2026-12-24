@testsnippet ShortEvolutions begin
    # A short evolution for the tests of trajectories and waveforms: a binary of two black
    # holes with unequal masses and spins along `ℓ̂`, evolved under TaylorT1 at 3.5PN from
    # `v = 1/5` to the frequency of the same binary at `v = 2/5`, which takes a few dozen
    # steps.  `at(u)` is that binary at `v = u`, and other keywords of `short_evolution`
    # pass through to `orbital_evolution`.
    using PostNewtonian: Ω

    at(u) = BBH(Quasicircular(0.6, 0.4, 0.3, -0.2, float(u), 0.0))
    function short_evolution(; order=7//2, v₀=1//5, vₗ=2//5, keywords...)
        scheme = TaylorT1(PNApproximation(order))
        return orbital_evolution(at(v₀), scheme; Ωₗ=Ω(at(vₗ)), keywords...)
    end
end

@testitem "An evolution stops at the latest frequency Ωₗ" setup = [ShortEvolutions] begin
    # An evolution ends where the frequency `Ω` reaches the latest frequency `Ωₗ`, which is
    # the frequency at `v = 1` unless it is given.  The moment is located on the solver's
    # dense output by a search that narrows to adjacent floating-point fractions of the
    # step, and the time made from that fraction adds a rounding, so `Ω` at the last step
    # differs from `Ωₗ` by about `Ω̇` times two spacings of floating-point numbers at the
    # final time, `2eps(t)`, plus a few roundings of `Ω`, `8eps(Ωₗ)`, plus the change of
    # `Ω = v³/M` across the spacing of the stored `v`, `3v² eps(v)/M`.  That is an estimate
    # and not a bound: the largest difference found, in a sweep of 237 evolutions, is about
    # 6 times as large, and 100 times is allowed.  This item checks that, and that
    # `terminated_by` names `Ωₗ`, for an evolution at 0PN from `v = 1/5` under the default
    # `Ωₗ`, where `Ω̇ = 3v²v̇/M` is about `5/M²`; for evolutions at 3.5PN to a given `Ωₗ` in
    # `Float64` and `Double64`; and for one at 0PN in `Float32`.  In `Float64`, about 3e-9
    # of `Ωₗ` is allowed in the first and 4e-12 in the second, while an evolution that
    # stopped at the end of a step would be wrong by several percent.  A failure means that
    # the evolution stopped somewhere other than where it was asked to, or named the wrong
    # reason.
    using DoubleFloats: Double64
    using PostNewtonian: scheme, tangent, terminated_by, times, v, M, Ω

    function final_error(trajectory, Ωₗ)
        last = trajectory[end]
        Ω̇ = 3v(last)^2 * v(tangent(last, scheme(trajectory))) / M(last)
        spacing = 3v(last)^2 * eps(v(last)) / M(last)
        rounding = 2Ω̇ * eps(times(trajectory)[end]) + 8eps(Ωₗ) + spacing
        return abs(Ω(last) - Ωₗ), 100rounding
    end

    newtonian = TaylorT1(PNApproximation(0))
    trajectory = orbital_evolution(at(1//5), newtonian)
    @test terminated_by(trajectory) == (forward=:Ωₗ,)
    gap, bound = final_error(trajectory, Ω(at(1)))
    @test gap ≤ bound

    trajectory = short_evolution()
    @test terminated_by(trajectory) == (forward=:Ωₗ,)
    gap, bound = final_error(trajectory, Ω(at(2//5)))
    @test gap ≤ bound

    precise(u) = BBH(Quasicircular(Double64.((6//10, 4//10, 3//10, -1//5, u, 0))...))
    Ωₗ = Ω(precise(2//5))
    trajectory = orbital_evolution(precise(3//10), TaylorT1(PNApproximation(7//2)); Ωₗ)
    @test terminated_by(trajectory) == (forward=:Ωₗ,)
    @test eltype(times(trajectory)) === Double64
    gap, bound = final_error(trajectory, Ωₗ)
    @test gap ≤ bound

    single(u) = BBH(Quasicircular(Float32.((6//10, 4//10, 3//10, -1//5, u, 0))...))
    Ωₗ = Ω(single(2//5))
    trajectory = orbital_evolution(single(1//5), newtonian; Ωₗ)
    @test terminated_by(trajectory) == (forward=:Ωₗ,)
    @test eltype(times(trajectory)) === Float32
    gap, bound = final_error(trajectory, Ωₗ)
    @test gap ≤ bound
end

@testitem "Saving keywords choose the kind of trajectory" setup = [ShortEvolutions] begin
    # With `saveat`, or with `save_everystep` or `dense` false, the solver does not keep a
    # dense output that is right between the saved times, so an evolution returns a set of
    # steps, which names the condition that ended it but does not have the solver's output.
    # With `save_start` or `save_end` false the dense output is right, and the trajectory
    # stores the solver's output.  This item compares each with the short evolution.  With
    # `dense = false` or `save_end = false` the steps are its steps exactly, because the
    # step at which a callback ends an evolution is saved in any case; with
    # `save_start = false` they lack the first, and with `save_everystep = false` they are
    # the first and the last.  Where the dense output is kept, it is the same exactly
    # between the steps.  With `saveat = 50` the times are the multiples of 50 and the last
    # time, and each state agrees with the dense output to within the local error that the
    # solver accepts, `ϵ (1 + |u|)` with `ϵ = eps()^(11/16)`, at most about `7e-9` in `Φ`,
    # which changes by at least 0.4 from one of these times to the next.  A failure means
    # that an evolution would save other steps than those asked for, or pair a state with
    # the wrong time.
    using PostNewtonian: Sampled, Solved, Trajectory, terminated_by, times, states
    using PostNewtonian: M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ
    using SciMLBase: ODESolution

    trajectory = short_evolution()
    ϵ = eps()^(11//16)
    for keywords ∈ ((; saveat=50.0), (; save_everystep=false), (; dense=false))
        steps = short_evolution(; keywords...)
        @test steps isa Trajectory{<:Sampled}
        @test terminated_by(steps) == (forward=:Ωₗ,)
        @test_throws MethodError ODESolution(steps)
    end
    for keywords ∈ ((; save_start=false), (; save_end=false))
        solved = short_evolution(; keywords...)
        @test solved isa Trajectory{<:Solved}
        between = (times(solved)[1:(end - 1)] + times(solved)[2:end]) / 2
        @test all(solved(t) == trajectory(t) for t ∈ between)
    end
    for keywords ∈ ((; dense=false), (; save_end=false))
        steps = short_evolution(; keywords...)
        @test times(steps) == times(trajectory)
        @test states(steps) == states(trajectory)
    end
    steps = short_evolution(; save_start=false)
    @test times(steps) == times(trajectory)[2:end]
    @test states(steps) == states(trajectory)[2:end]
    steps = short_evolution(; save_everystep=false)
    @test times(steps) == times(trajectory)[[1, end]]
    @test states(steps) == states(trajectory)[[1, end]]

    sampled = short_evolution(; saveat=50.0)
    final = times(trajectory)[end]
    @test times(sampled) == [0:50.0:final; final]
    for (t, binary) ∈ zip(times(sampled), sampled)
        expected = trajectory(t)
        for q ∈ (M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ)
            @test abs(q(binary) - q(expected)) ≤ ϵ * (1 + abs(q(expected)))
        end
    end
    @test sampled(times(sampled)[2]) == sampled[2]
    @test_throws "evaluated only at" sampled(25.0)
end

@testitem "Keywords that cannot be honored are refused" setup = [ShortEvolutions] begin
    # Each step of a trajectory is a whole state, so `orbital_evolution` refuses the
    # solver's keywords `save_idxs` and `save_on`, which would save part of each state or
    # none, with an `ArgumentError` in whose message each one that was given is named.  It
    # refuses `dense = true` beside `saveat` or `save_everystep = false`, with which the
    # solver's dense output is wrong between the saved times.  It refuses `tspan`, with or
    # without `Ωₑ`, because the solver would use the one span for both directions.  The
    # earliest frequency `Ωₑ` is the end of an evolution backward in time, so one at or
    # above the frequency of the binary, or one that is not positive, raises an
    # `ArgumentError`.  A failure means that a trajectory could be returned with partial
    # states, with a dense output that is wrong, or with times that are out of order, or
    # that a backward evolution would be started toward a frequency that it cannot reach.
    using PostNewtonian: Ω
    scheme = TaylorT1(PNApproximation(0))
    for keyword ∈ (:save_idxs, :save_on)
        given = NamedTuple{(keyword,)}((false,))
        @test_throws ArgumentError orbital_evolution(at(1//5), scheme; given...)
        @test_throws "Got `$keyword`." orbital_evolution(at(1//5), scheme; given...)
    end
    @test_throws "Got `save_idxs`, `save_on`." orbital_evolution(
        at(1//5), scheme; save_idxs=5, save_on=false
    )
    for keywords ∈ ((; saveat=50.0), (; save_everystep=false))
        @test_throws ArgumentError orbital_evolution(
            at(1//5), scheme; keywords..., dense=true
        )
        @test_throws "`dense = true` cannot be given" orbital_evolution(
            at(1//5), scheme; keywords..., dense=true
        )
    end
    for keywords ∈ ((;), (; Ωₑ=Ω(at(9//50))))
        @test_throws ArgumentError short_evolution(; keywords..., tspan=(0.0, 10.0))
        @test_throws "Got `tspan = (0.0, 10.0)`." short_evolution(;
            keywords..., tspan=(0.0, 10.0)
        )
    end
    for Ωₑ ∈ (Ω(at(1//5)), Ω(at(3//10)), 0.0)
        @test_throws ArgumentError orbital_evolution(at(1//5), scheme; Ωₑ)
        @test_throws "is not positive and below" orbital_evolution(at(1//5), scheme; Ωₑ)
    end
end

@testitem "The inputs of an evolution are checked before it starts" setup = [
    ShortEvolutions
] begin
    # Before the solver starts, `orbital_evolution` checks that the binary is valid, that
    # its `v` is positive, that the tangent of the scheme at the binary is finite, that
    # every other condition of the scheme's termination is positive, and that `Ωₗ` is above
    # the frequency of the binary, and it raises an `ArgumentError` otherwise.  The validity
    # and `v` come first, because a formula may not be defined outside them.  This item
    # breaks each in turn: a binary at an infinite `v`, whose frequency `v³/M` is infinite;
    # a spin of magnitude above 1, whose condition `χ₁deficit` is negative; a negative `v`
    # at 3.5PN, where the series of the flux contains `ln(v)`; and an `Ωₗ` at or below the
    # frequency of the binary.  A failure means that the solver would be started on a binary
    # that it cannot evolve, and the problem would be reported later, or not at all.
    using PostNewtonian: Ω
    scheme = TaylorT1(PNApproximation(0))
    unbounded = BBH(Quasicircular(0.6, 0.4, 0.3, -0.2, Inf, 0.0))
    spinning = BBH(Quasicircular(0.6, 0.4, 1.01, -0.2, 0.2, 0.0))
    @test_throws "are not finite" orbital_evolution(unbounded, scheme)
    @test_throws "Condition: `χ₁deficit =" orbital_evolution(spinning, scheme)
    @test_throws "Condition: `v = -0.2`" orbital_evolution(
        at(-1//5), TaylorT1(PNApproximation(7//2))
    )
    for Ωₗ ∈ (Ω(at(1//5)), Ω(at(1//10)))
        @test_throws ArgumentError orbital_evolution(at(1//5), scheme; Ωₗ)
        @test_throws "is not above the frequency" orbital_evolution(at(1//5), scheme; Ωₗ)
    end
end

@testitem "An evolution that ends early warns unless quiet" setup = [
    ShortEvolutions, ToySchemes
] begin
    # An evolution that ends for any reason but the latest frequency `Ωₗ` logs a warning
    # that names the condition, unless `quiet` is true, because the caller asked for the
    # evolution to reach `Ωₗ`.  This item ends an evolution early by a condition of the toy
    # scheme `Ceiling`, and checks the warning, and that the same evolution when it is
    # quiet, or an evolution that reaches `Ωₗ`, does not log anything.  It also ends an
    # evolution with the solver's keyword `maxiters`, which passes through to the solver,
    # whose own warning is allowed here.  A failure means that an evolution could end early
    # without anyone being told, or that a quiet evolution would still log.
    using PostNewtonian: terminated_by, Ω
    using .ToySchemes: Ceiling

    scheme = TaylorT1(PNApproximation(0))
    ceiling = Ceiling(scheme, 3//10)
    pattern = (:warn, r"ended before the binary reached `Ωₗ`, by the\ncondition `ceiling`")
    @test_logs pattern orbital_evolution(at(1//5), ceiling)
    @test_logs orbital_evolution(at(1//5), ceiling; quiet=true)
    @test_logs orbital_evolution(at(1//5), scheme; Ωₗ=Ω(at(2//5)))

    pattern = (:warn, r"by the\ncondition `MaxIters`")
    trajectory = @test_logs pattern match_mode = :any orbital_evolution(
        at(1//5), scheme; maxiters=5
    )
    @test terminated_by(trajectory) == (forward=:MaxIters,)
end

@testitem "A backward evolution stops at the earliest frequency Ωₑ" setup = [
    ShortEvolutions
] begin
    # With the earliest frequency `Ωₑ`, an evolution also runs backward in time, and ends
    # where `Ω` falls to `Ωₑ`, which is the first step of the trajectory.  The moment is
    # located as for the latest frequency `Ωₗ`, so `Ω` there differs from `Ωₑ` by about `Ω̇`
    # times two spacings of floating-point numbers at that time, plus a few roundings of
    # `Ω`, as is explained in the item for `Ωₗ`, plus the change of `Ω = v³/M` across the
    # rounding of `v`.  Early in the inspiral `Ω̇` is small, and that rounding is the largest
    # part.  It comes from the dense output, a sum of about twenty terms, and is taken as 16
    # spacings of `v`.  As in that item, 100 times this estimate is allowed.  This item
    # checks that at both ends, that `terminated_by` names both, and that the evolution
    # forward is the one that is made without `Ωₑ`, for the three schemes at 3.5PN in
    # `Float64` and for TaylorT1 at 0PN in `Double64`.  In `Float64`, about 1e-12 of `Ωₑ` is
    # allowed, while a backward evolution that stopped at the end of a step, and not where
    # it was asked to, would be wrong by several percent.
    using DoubleFloats: Double64
    using PostNewtonian: scheme, tangent, terminated_by, times, v, M, Ω, TaylorT4, TaylorT5

    function end_error(binary, time, target, scheme)
        Ω̇ = 3v(binary)^2 * v(tangent(binary, scheme)) / M(binary)
        spacing = 3v(binary)^2 * eps(v(binary)) / M(binary)
        rounding = 2Ω̇ * eps(abs(time)) + 8eps(target) + 16spacing
        return abs(Ω(binary) - target), 100rounding
    end
    precise(u) = BBH(Quasicircular(Double64.((6//10, 4//10, 3//10, -1//5, u, 0))...))
    a = PNApproximation(7//2)
    for (make, S) ∈ (
        (at, TaylorT1(a)),
        (at, TaylorT4(a)),
        (at, TaylorT5(a)),
        (precise, TaylorT1(PNApproximation(0))),
    )
        Ωₑ, Ωₗ = Ω(make(9//50)), Ω(make(2//5))
        both = orbital_evolution(make(1//5), S; Ωₑ, Ωₗ)
        @test terminated_by(both) == (backward=:Ωₑ, forward=:Ωₗ)
        for (i, target) ∈ ((1, Ωₑ), (length(both), Ωₗ))
            gap, bound = end_error(both[i], times(both)[i], target, S)
            @test gap ≤ bound
        end
        forward = orbital_evolution(make(1//5), S; Ωₗ)
        @test both[(end - length(forward) + 1):end] == forward
    end
end

@testitem "A backward evolution that ends early warns unless quiet" setup = [
    ShortEvolutions
] begin
    # An evolution backward in time that ends for any reason but the earliest frequency `Ωₑ`
    # logs a warning of its own, which names the condition and gives `v` where the solver
    # stopped, unless `quiet` is true.  This item ends the backward evolution alone, by a
    # callback of the caller's that stops at the time -1000, and checks that the warning is
    # the only one, that `terminated_by` names each direction's own condition, and that a
    # quiet evolution doesn't log anything.  With `saveat`, the solver doesn't save the step
    # at which it stopped, and the warning must still give `v` there, exactly, not at a
    # saved step.  A failure means that a trajectory could begin later than it was asked to
    # without anyone being told, or that the warning would give the wrong `v`.
    using PostNewtonian: terminated_by, v, Ω
    using SciMLBase: DiscreteCallback, terminate!

    early = DiscreteCallback(
        (_, t, _) -> t < -1000, terminate!; save_positions=(false, false)
    )
    evolution(; keywords...) =
        short_evolution(; Ωₑ=Ω(at(9//50)), callback=early, keywords...)
    trajectory = @test_logs evolution(; quiet=true)
    @test terminated_by(trajectory) == (backward=:Terminated, forward=:Ωₗ)

    warning =
        "The backward evolution ended before the binary reached\n" *
        "`Ωₑ`, by the condition `Terminated`, at\n" *
        "`v = $(v(trajectory[1]))`.\n" *
        "See the docstring of `terminated_by`."
    @test_logs (:warn, warning) evolution()
    @test_logs (:warn, warning) evolution(; saveat=[10.0])
end

@testitem "An evolution backward retraces one forward" setup = [
    ShortEvolutions, PrecessingBinaries
] begin
    # The tangent of a binary doesn't depend on the time, so a binary that is evolved
    # forward and then backward from its last state must pass through its first state again.
    # This item evolves a precessing binary under each scheme at 3.5PN from `v = 1/5` to
    # 2/5, and then from the last step back to the first frequency, and compares the numbers
    # of the state, and the time that each direction takes.  The solver accepts a local
    # error of `ϵ (1 + |u|)` for a number `u`, with `ϵ = eps()^(11/16)`, about 1.7e-11, and
    # takes about 670 steps in each direction.  The largest differences found are about
    # `1.5ϵ`, and `100ϵ` is allowed.  So an error of about 2e-9 in either direction would be
    # detected, such as a rate with the wrong sign in one of them, which would be an error
    # of order one, or absorption that is left out of one, which changes a spin by 5e-5.
    using PostNewtonian: terminated_by, times, states, Φ, Ω, TaylorT4, TaylorT5

    tolerance = 100eps()^(11//16)
    start, a = precessing(; v=1//5), PNApproximation(7//2)
    Ωₑ, Ωₗ = Ω(start), Ω(precessing(; v=2//5))
    for scheme ∈ (TaylorT1(a), TaylorT4(a), TaylorT5(a))
        forward = orbital_evolution(start, scheme; Ωₗ)
        there = forward[end]
        both = orbital_evolution(there, scheme; Ωₑ, Ωₗ=101Ω(there) / 100)
        @test terminated_by(both) == (backward=:Ωₑ, forward=:Ωₗ)
        @test Φ(there) - Φ(start) > 100
        for (one, other) ∈ zip(Tuple(states(both)[1]), Tuple(start.state))
            @test one ≈ other atol = tolerance * (1 + abs(other))
        end
        @test -times(both)[1] ≈ times(forward)[end] rtol = tolerance
    end
end

@testitem "A precessing binary evolves under each scheme" setup = [
    ShortEvolutions, PrecessingBinaries
] begin
    # A binary whose spins precess is evolved with the state `Quasispherical`, whose rotor
    # is a stored quaternion that isn't normalized during the evolution.  This item evolves
    # one under each scheme at 3.5PN from `v = 1/5` to 2/5 and checks that it ends at the
    # latest frequency, that the direction `ℓ̂` of the orbital axis has moved, and that the
    # norm of the quaternion has stayed 1 to within the solver's local error in each step,
    # `ϵ = eps()^(11/16)`, times the number of steps, about 1e-8.  It then evolves a binary
    # with spins along `ℓ̂` in both states, from the same `v`, and compares the two at fifty
    # common times.  The solver takes 35 steps for one and 650 for the other, whose rotor
    # turns with the orbit, so the two make different errors.  They are compared to `100ϵ`,
    # about 2e-9, of `v` and of `Φ`, and the largest differences found are about `8ϵ`.  The
    # direction `n̂` of the separation is wrong by the error of the phase, so it is compared
    # to `100ϵ` of `1 + Φ`; `ℓ̂` and the spins hardly change, and are compared to `ϵ`.  So
    # an error of about 2e-9 in the rate of `v` or of `Φ`, or in the rate at which the frame
    # turns, would be detected in either state.  The precession is zero for this binary, so
    # an error in it would not be; it is tested with the tangents.
    using PostNewtonian: terminated_by, times, states, v, Φ, n̂, ℓ̂, Ω, TaylorT4, TaylorT5
    using PostNewtonian: χ⃗₁, χ⃗₂

    ϵ, a = eps()^(11//16), PNApproximation(7//2)
    Ωₗ = Ω(at(2//5))
    norm_of_q(state) = hypot(state.Rʷ, state.Rˣ, state.Rʸ, state.Rᶻ)
    for scheme ∈ (TaylorT1(a), TaylorT4(a), TaylorT5(a))
        trajectory = orbital_evolution(precessing(; v=1//5), scheme; Ωₗ)
        @test terminated_by(trajectory) == (forward=:Ωₗ,)
        @test abs(ℓ̂(trajectory[end]) - ℓ̂(trajectory[1])) > 0.05
        bound = length(trajectory) * ϵ
        @test all(abs(norm_of_q(state) - 1) ≤ bound for state ∈ states(trajectory))

        whole = BBH(; M₁=0.6, M₂=0.4, χ⃗₁=(0.0, 0.0, 0.3), χ⃗₂=(0.0, 0.0, -0.2), v=0.2, Φ=0.0)
        one = orbital_evolution(at(1//5), scheme; Ωₗ)
        other = orbital_evolution(whole, scheme; Ωₗ)
        for t ∈ range(0, min(times(one)[end], times(other)[end]); length=50)
            here, there = one(t), other(t)
            @test v(there) ≈ v(here) rtol = 100ϵ
            @test Φ(there) ≈ Φ(here) rtol = 100ϵ atol = 100ϵ
            @test n̂(there) ≈ n̂(here) atol = 100ϵ * (1 + Φ(here))
            @test ℓ̂(there) ≈ ℓ̂(here) atol = ϵ
            @test χ⃗₁(there) ≈ χ⃗₁(here) atol = ϵ
            @test χ⃗₂(there) ≈ χ⃗₂(here) atol = ϵ
        end
    end
end

@testitem "An evolution ends where the separation can't be found" begin
    # The precession depends on the separation `r`, which is found by an iteration that
    # converges only up to some `v`: for the binary of this item at 3.5PN, up to a `v` near
    # 0.75.  Beyond that, as at a state whose numbers are `NaN`, the rates are `NaN`, so
    # that the solver takes smaller steps, and the evolution must end there by one of its
    # conditions, and not by an error, which would lose the trajectory.  This item checks
    # the rates at `NaN`, and evolves the binary under TaylorT4 toward the default `Ωₗ`, at
    # `v = 1`, in `Float64` and `Float32`.  The last steps are so short that rounding
    # decides which condition ends the evolution, so either `nonfinite` or `dtmin` is
    # accepted, but not `v̇`, because `v̇` doesn't depend on `r` and is positive there.
    # Every state must be finite, and the evolution must come within 0.05 of the greatest
    # `v`.  A second binary, with every known term, is checked for the name alone: the
    # solver ends it at a step whose dense output is `NaN`, where `v̇` is easily blamed.  A
    # failure means that a binary could be evolved to a lower `Ωₗ`, but that asking for more
    # would raise an error, return a last state that isn't finite, or give a false reason.
    using PostNewtonian: Quasispherical, TaylorT4, terminated_by, states, v, v̇ₜ₄
    using SciMLBase: ODEProblem

    scheme = TaylorT4(PNApproximation(7//2))
    numbers = (1//2, 1//2, 0, 1//5, -9//10, -1//5, 7//10, -2//5, 1, 0, 0, 0, 1//5, 0)
    for T ∈ (Float64, Float32)
        binary = BBH(Quasispherical(T.(numbers)...))
        rates = ODEProblem(binary, scheme, (zero(T), one(T))).f
        @test all(isfinite, rates(binary.state, nothing, zero(T)))
        @test all(isnan, rates(T(NaN) * binary.state, nothing, zero(T)))

        trajectory = orbital_evolution(binary, scheme; quiet=true)
        @test terminated_by(trajectory).forward ∈ (:nonfinite, :dtmin)
        @test 7//10 < v(trajectory[end]) < 4//5
        @test all(state -> all(isfinite, state), states(trajectory))
    end

    binary = BBH(; M₁=0.5, M₂=0.5, χ⃗₁=(0, 0, -0.5), χ⃗₂=(0, 0, -0.3), v=0.3)
    trajectory = orbital_evolution(binary, TaylorT4(PNApproximation()); quiet=true)
    @test terminated_by(trajectory).forward ∈ (:nonfinite, :dtmin)
    @test v̇ₜ₄(trajectory[end], PNApproximation()) > 0
end

@testitem "An evolution that starts in the up–down instability warns" begin
    # The precession equations of an up–down binary are unstable while `Ω` is between
    # `Ω_ud₊` and `Ω_ud₋`, so an evolution that starts there logs a warning, unless `quiet`
    # is true.  For the masses 0.7 and 0.3 and the spins 0.8 and -0.8, the range starts near
    # `v = 0.26`, and it ends far above `v = 1`.  This item starts one evolution inside the
    # range, at `v = 0.3`, and compares the numbers in the warning with those of the
    # binary.  It then checks that a warning isn't logged by a quiet evolution, by one that
    # starts below the range, at `v = 0.2`, and enters it later, or by one from `v = 0.3`
    # with the signs of the spins exchanged.  For the masses 0.51 and 0.49 and the spins 0.2
    # and -0.9, the range is from about `v = 0.02` to 0.17, so an evolution from `v = 0.1`
    # must log the warning, and one from `v = 0.2`, above the range, must not.  A warning is
    # logged or not, so any error in the condition that changes one of these six cases is
    # detected.
    using PostNewtonian: Ω, Ω_ud₊, Ω_ud₋

    binary(v, sign=1) = BBH(Quasicircular(0.7, 0.3, 0.8sign, -0.8sign, v, 0.0))
    scheme, Ωₗ = TaylorT1(PNApproximation(7//2)), Ω(binary(0.35))
    inside, below, exchanged = binary(0.3), binary(0.2), binary(0.3, -1)
    @test Ω(below) < Ω_ud₊(below) < Ω(inside) < Ω_ud₋(inside)

    range = "`$(Ω_ud₊(inside)) < $(Ω(inside)) < $(Ω_ud₋(inside))`"
    warning = Regex("up–down.*\\Q$range\\E", "s")
    @test_logs (:warn, warning) orbital_evolution(inside, scheme; Ωₗ)
    @test_logs orbital_evolution(inside, scheme; Ωₗ, quiet=true)
    @test_logs orbital_evolution(below, scheme; Ωₗ)
    @test_logs orbital_evolution(exchanged, scheme; Ωₗ)

    narrow(v) = BBH(Quasicircular(0.51, 0.49, 0.2, -0.9, v, 0.0))
    inside, above = narrow(0.1), narrow(0.2)
    @test Ω_ud₊(inside) < Ω(inside) < Ω_ud₋(inside) < Ω(above)
    @test_logs (:warn, r"up–down") orbital_evolution(inside, scheme; Ωₗ=Ω(narrow(0.11)))
    @test_logs orbital_evolution(above, scheme; Ωₗ=Ω(narrow(0.25)))
end
