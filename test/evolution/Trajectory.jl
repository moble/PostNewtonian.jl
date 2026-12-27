@testitem "A trajectory is indexed by step and by time" setup = [ShortEvolutions] begin
    # A trajectory that an evolution returns is a vector of the binary at each step of the
    # solver, with the time of each step, and it is evaluated at any time from the first
    # step through the last by the solver's dense output.  This item checks that `times` and
    # `states` have one entry for each step, that `trajectory[i]` is the binary at step `i`
    # with the parameters of the initial binary, and that `trajectory(t)` at the time of a
    # step is that step.  The dense output of a step reproduces its end only to within the
    # local error that the solver accepts, `abstol + reltol |u|`, which is `ϵ (1 + |u|)` for
    # `v` and `Φ` with the default `ϵ = eps()^(11/16)`, while the masses and the spins do
    # not change and must be exact.  Between two steps `v` lies between their values,
    # because it only grows, and at a time outside the steps the trajectory raises an
    # `ArgumentError`.  A failure means that a step would be paired with the wrong time, or
    # that the trajectory would extrapolate past its steps.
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
        for q ∈ (M₁, M₂, χ₁ˡ, χ₂ˡ)
            @test q(at_time) == q(binary)
        end
        for q ∈ (v, Φ)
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
