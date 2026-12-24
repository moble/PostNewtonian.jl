@testitem "A trajectory is indexed by step and by time" setup = [ShortEvolutions] begin
    # A trajectory that an evolution returns is a vector of the binary at each step of the
    # solver, with the time of each step, and it is evaluated at any time from the first
    # step through the last by the solver's dense output.  This item checks that `times` and
    # `states` have one entry for each step, that `trajectory[i]` is the binary at step `i`
    # with the parameters of the initial binary, and that `trajectory(t)` at the time of a
    # step is that step.  The dense output of a step reproduces its end only to within the
    # local error that the solver accepts, `abstol + reltol |u|`, which is `ϵ (1 + |u|)`
    # with the default `ϵ = eps()^(11/16)` for every stored number of this binary, whose
    # total mass is 1.  Between two steps `v` lies between their values, because it only
    # grows, and at a time outside the steps the trajectory raises an `ArgumentError`.  A
    # failure means that a step would be paired with the wrong time, or that the trajectory
    # would extrapolate past its steps.
    using PostNewtonian: times, states, M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ

    trajectory = short_evolution()
    ϵ = eps()^(11//16)
    n = length(trajectory)
    @test length(times(trajectory)) == length(states(trajectory)) == n > 10
    @test trajectory[1] == at(1//5)
    for i ∈ 1:n
        binary = trajectory[i]
        @test binary isa BBH
        @test binary.state == states(trajectory)[i]
        at_time = trajectory(times(trajectory)[i])
        @test at_time isa BBH
        for q ∈ (M₁, M₂, χ₁ˡ, χ₂ˡ, v, Φ)
            @test abs(q(at_time) - q(binary)) ≤ ϵ * (1 + abs(q(binary)))
        end
    end
    for i ∈ 1:(n - 1)
        t = (times(trajectory)[i] + times(trajectory)[i + 1]) / 2
        @test v(trajectory[i]) < v(trajectory(t)) < v(trajectory[i + 1])
    end
    @test_throws ArgumentError trajectory(times(trajectory)[end] + 1)
    @test_throws "Got `t = -1.0`" trajectory(-1.0)
end

@testitem "A selection of a trajectory is a set of steps" setup = [ShortEvolutions] begin
    # Selecting steps of a trajectory, as `trajectory[i:j]`, `trajectory[:]`, or
    # `trajectory[mask]`, or times, as `trajectory(times)`, gives a trajectory that stores a
    # set of steps, which is the second kind of storage, and code written for one kind works
    # on the other.  This item checks that a set of steps has the times and the states that
    # were selected, and gives the same binaries, scheme, approximation, and values of a
    # quantity as the evolution where both apply, all exactly, and that one made from data,
    # as `Trajectory(scheme, parameters, Sampled(times, states))`, is the same.  A set of
    # steps can be evaluated only at the times of its steps, it needs one time for each
    # state, and it does not have a record of the end of an evolution or the solver's
    # output, so a call that goes against any of these raises an error.  A failure means
    # that the two kinds of trajectory would give different answers to the same question.
    using PostNewtonian: Sampled, Solved, times, states, scheme, approximation
    using PostNewtonian: terminated_by, v, Φ, Trajectory
    using SciMLBase: ODESolution

    trajectory = short_evolution()
    n = length(trajectory)
    steps = trajectory[:]
    @test trajectory isa Trajectory{<:Solved}
    @test steps isa Trajectory{<:Sampled}
    @test times(steps) == times(trajectory)
    @test states(steps) == states(trajectory)
    @test collect(steps) == collect(trajectory)
    @test all(steps(t) == trajectory[i] for (i, t) ∈ enumerate(times(trajectory)))
    @test scheme(steps) === scheme(trajectory)
    @test approximation(steps) === approximation(trajectory)
    @test v(steps) == v(trajectory)

    some = trajectory[3:7]
    @test some isa Trajectory{<:Sampled}
    @test times(some) == times(trajectory)[3:7]
    @test collect(some) == collect(trajectory)[3:7]
    @test collect(steps[3:7]) == collect(some)
    mask = isodd.(1:n)
    @test collect(trajectory[mask]) == collect(trajectory)[mask]

    chosen = range(times(trajectory)[1], times(trajectory)[end]; length=5)
    sampled = trajectory(chosen)
    @test sampled isa Trajectory{<:Sampled}
    @test times(sampled) == collect(chosen)
    @test collect(sampled) == [trajectory(t) for t ∈ chosen]

    made = Trajectory(
        scheme(trajectory), at(1//5).parameters, Sampled(times(steps), states(steps))
    )
    @test collect(made) == collect(steps)
    @test Φ(made) == Φ(trajectory)

    @test_throws "evaluated only at" steps(sum(times(trajectory)[1:2]) / 2)
    @test_throws "one time for each state" Sampled(times(steps)[1:2], states(steps))
    @test_throws "does not record the condition" terminated_by(steps)
    @test_throws MethodError ODESolution(steps)
end

@testitem "q(trajectory) is the value of q at each step" setup = [ShortEvolutions] begin
    # A quantity `q` called on a trajectory, `q(trajectory)`, gives its value at each step
    # under the approximation of the trajectory, and the same values are given by
    # broadcasting, `q.(trajectory, approximation)`, in which the approximation is one
    # value.  The record of the evolution and the solver's own output are given by
    # `terminated_by` and `ODESolution(trajectory)`, whose times and states are those of
    # the trajectory itself.  This item checks these exactly for the frequency `Ω`, the
    # energy `ℰ`, and the flux `ℱ`.  A failure means that a quantity along a trajectory
    # would be evaluated under another approximation, or that the solver's output would be
    # a copy that could differ from the trajectory.
    using PostNewtonian: approximation, terminated_by, times, states, Ω, ℰ, ℱ
    using SciMLBase: ODESolution

    trajectory = short_evolution()
    a = approximation(trajectory)
    @test a === PNApproximation(7//2)
    for q ∈ (Ω, ℰ, ℱ)
        @test q(trajectory) == [q(binary, a) for binary ∈ trajectory]
        @test q.(trajectory, a) == q(trajectory)
    end
    @test terminated_by(trajectory) == (forward=:Ωₗ,)
    @test ODESolution(trajectory).t === times(trajectory)
    @test ODESolution(trajectory).u === states(trajectory)
end

@testitem "A trajectory in both directions is one vector" setup = [ShortEvolutions] begin
    # With the earliest frequency `Ωₑ`, a binary is evolved backward in time as well as
    # forward, as two problems for the solver, and the trajectory joins the two solutions.
    # This item checks, exactly, that its times increase, that the initial binary appears
    # once, at the time 0, that the steps from there on are those of the same evolution
    # without `Ωₑ`, and that the steps before it are those of the backward solution in
    # reverse.  Evaluating the trajectory at a time must give the dense output of the
    # solution that covers that time.  `ODESolution` must return each solution by its
    # direction, and raise an error where the direction is missing, or isn't one that was
    # solved.  A failure means that a step would be lost, repeated, or paired with the wrong
    # time, or that a time would be evaluated on the wrong solution, outside its span.
    using PostNewtonian: times, states, Ω
    using SciMLBase: ODESolution

    forward = short_evolution()
    both = short_evolution(; Ωₑ=Ω(at(9//50)))
    t = times(both)
    i₀ = findfirst(==(0), t)
    @test length(both) == length(t) == length(states(both))
    @test all(diff(t) .> 0)
    @test i₀ > 10
    @test count(==(at(1//5)), both) == 1 && both[i₀] == at(1//5)
    @test t[i₀:end] == times(forward) && states(both)[i₀:end] == states(forward)
    @test [binary.state for binary ∈ both] == states(both)

    backward = ODESolution(both, :backward)
    @test ODESolution(both, :forward).u == ODESolution(forward).u
    @test reverse(backward.t) == t[1:i₀] && reverse(backward.u) == states(both)[1:i₀]
    for time ∈ (t[1:(end - 1)] + t[2:end]) / 2
        solution = ODESolution(both, time < 0 ? :backward : :forward)
        @test both(time).state == solution(time)
    end
    @test_throws "cannot be evaluated at any other time" both(t[1] - 1)

    @test_throws ArgumentError ODESolution(both)
    @test_throws "`ODESolution(trajectory, :backward)` and" ODESolution(both)
    @test_throws "Got `sideways`" ODESolution(both, :sideways)
    @test_throws "Got `backward`" ODESolution(forward, :backward)
    @test ODESolution(forward, :forward) === ODESolution(forward)
end

@testitem "Saving keywords apply to both directions of an evolution" setup = [
    ShortEvolutions
] begin
    # The keywords that choose which steps are saved pass to the solver in both directions,
    # and each solver saves the times that its evolution covers.  This item checks the times
    # of each set of steps exactly.  A vector `saveat` gives its own times, each once, where
    # it lies on both sides of the initial time, with or without that time, and where it
    # lies on one side alone, for which the other solver doesn't save anything.  A number
    # gives its multiples and the two ends.  With `save_everystep = false` the steps are the
    # initial binary and the two ends, and with `save_start = false` the initial binary is
    # left out.  Each state agrees with the dense output of the whole evolution to within
    # the local error that the solver accepts, `ϵ (1 + |u|)` with `ϵ = eps()^(11/16)`, while
    # `Φ` changes by at least 0.08 from one of these times to the next.  A failure means
    # that an evolution would save steps that weren't asked for, or leave out one that was.
    using PostNewtonian: Sampled, Trajectory, times, states, Ω

    ϵ = eps()^(11//16)
    evolution(; keywords...) = short_evolution(; Ωₑ=Ω(at(9//50)), keywords...)
    whole = evolution()
    first_time, last_time = times(whole)[[1, end]]
    for saveat ∈ (
        [-3000.0, -10.0, 0.0, 10.0, 5000.0],
        [-3000.0, -10.0, 10.0, 5000.0],
        [-3000.0, -10.0],
        [10.0, 5000.0],
        -3000.0:1500.0:3000.0,
    )
        steps = evolution(; saveat)
        @test steps isa Trajectory{<:Sampled}
        @test times(steps) == saveat
        for (time, state) ∈ zip(times(steps), states(steps))
            expected = whole(time).state
            @test all(abs.(state - expected) .≤ ϵ .* (1 .+ abs.(expected)))
        end
    end

    multiples = 1000 * (ceil(first_time / 1000):floor(last_time / 1000))
    @test times(evolution(; saveat=1000.0)) == [first_time; multiples; last_time]
    @test times(evolution(; save_everystep=false)) == [first_time, 0, last_time]
    @test times(evolution(; save_start=false)) == filter(!=(0), times(whole))
end
