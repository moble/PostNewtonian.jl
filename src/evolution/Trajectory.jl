# `Trajectory`: a vector of binaries with their times, the scheme, and the approximation.

"""
    Solved(forward, backward, terminated_by)

What a [`Trajectory`](@ref) stores when it is the output of an evolution with the solver's
dense output: the solver's `ODESolution` of the forward evolution and that of the backward
evolution, or `nothing`, each untouched, and the names of the conditions that ended them.

Its steps are those that the solver took, from the earliest time to the latest, with the
initial binary once, and it can be evaluated at any time from the first step through the
last by the dense output of the solution that covers that time.
"""
struct Solved{F,B}
    forward::F
    backward::B
    terminated_by::NamedTuple
end

"""
    Sampled(times, states)
    Sampled(times, states, terminated_by)

What a [`Trajectory`](@ref) stores when it is a set of steps: the time of each step in one
vector, the [`BinaryState`](@ref) of each step in another, and the names of the conditions
that ended the evolution that returned it, as [`terminated_by`](@ref) gives them, or
`nothing`.

An evolution returns a set of steps when it is given a keyword such as `saveat` or
`dense = false`, as described in the docstring of [`orbital_evolution`](@ref).  A set of
steps that is selected from a trajectory or made from data does not have the name.  It does
not have the solver's dense output, so it can be evaluated only at the times of its steps.
"""
struct Sampled{T,S<:BinaryState}
    times::Vector{T}
    states::Vector{S}
    terminated_by::Union{Nothing,NamedTuple}
    function Sampled(
        times::Vector{T}, states::Vector{S}, terminated_by=nothing
    ) where {T,S<:BinaryState}
        length(times) == length(states) || throw(
            ArgumentError(
                "\nA set of steps needs one time for each state.\n" *
                "Got `$(length(times))` times and `$(length(states))` states.\n" *
                "See the docstring of `Sampled`.",
            ),
        )
        return new{T,S}(times, states, terminated_by)
    end
end

"""
    Trajectory(scheme, parameters, storage)

A binary along its evolution: a vector of the [`Binary`](@ref) at each step, with the time
of each step, the [`Scheme`](@ref) under which the binary evolved, and the parameters of the
binary, which do not evolve.

The type of what a trajectory stores is its first type parameter, and there are two kinds
of storage.  [`orbital_evolution`](@ref) returns a trajectory that stores the solver's
output, [`Solved`](@ref).  A selection of steps or of times returns one that stores a set of
steps, [`Sampled`](@ref), as does an evolution that is given a keyword such as `saveat`,
which asks the solver to save less.  A set of steps can also be made from data, as in
`Trajectory(scheme, parameters, Sampled(times, states))`.  Indexing, selection, and
quantities work in the same way on both kinds; [`terminated_by`](@ref) has a method only
for a trajectory that an evolution returned, `ODESolution` only for one that stores the
solver's output, and a set of steps can be evaluated only at its own times.

  - `trajectory[i]` is the binary at step `i`, by value.
  - `trajectory(t)` is the binary at the time `t`, by the solver's dense output, which
    covers the times from the first step through the last.  A set of steps gives the step
    at one of its own times.  Either raises an error at any other time.
  - `trajectory[i:j]`, `trajectory[:]`, and `trajectory[mask]` are sets of the steps that
    are selected, and `trajectory(times)` is the set of the binaries at those times.
  - [`times`](@ref), [`states`](@ref), [`scheme`](@ref), and [`approximation`](@ref) give
    what the trajectory stores.
  - [`terminated_by`](@ref) and `ODESolution(trajectory)` give the condition that ended an
    evolution and the solver's own output; an evolution in both directions has two
    solutions, given by `ODESolution(trajectory, :backward)` and
    `ODESolution(trajectory, :forward)`.
  - A quantity `q` gives its value at each step as `q(trajectory)`, under the approximation
    of the trajectory, as described in the docstring of [`Quantity`](@ref).
"""
struct Trajectory{Storage,B<:Binary,Sch<:Scheme,P<:BinaryParameters} <: AbstractVector{B}
    scheme::Sch
    parameters::P
    storage::Storage
    function Trajectory(
        scheme::Sch, parameters::P, storage
    ) where {Sch<:Scheme,P<:BinaryParameters}
        B = Binary{state_type(storage),P}
        return new{typeof(storage),B,Sch,P}(scheme, parameters, storage)
    end
end

# The type of the state of each step.
state_type(storage::Solved) = eltype(storage.forward.u)
state_type(storage::Sampled) = eltype(storage.states)

# The number of steps of the backward solution that come before the initial binary, which
# is the first step of both solutions unless `save_start` is false.
backward_steps(::Solved{<:Any,Nothing}) = 0
function backward_steps(storage::Solved)
    t = storage.backward.t
    return if isempty(t) || first(t) != first(storage.backward.prob.tspan)
        length(t)
    else
        length(t) - 1
    end
end

# The index of step `i` in one of the two solutions: the backward steps are reversed, so
# that the times increase.
function solution_index(storage::Solved, i)
    n = backward_steps(storage)
    return if i ≤ n
        (storage.backward, length(storage.backward.t) - i + 1)
    else
        (storage.forward, i - n)
    end
end
step_count(storage::Solved) = backward_steps(storage) + length(storage.forward.t)
step_count(storage::Sampled) = length(storage.times)

"""
    times(trajectory)
    times(waveform)

The time of each step of a trajectory, or of each sample of a waveform.

For a trajectory that an evolution in one direction returned, this is the solver's own
vector of times, and not a copy; for one in both directions, it is a new vector, of the
backward steps and then the forward steps.
"""
function times end
times(storage::Solved{<:Any,Nothing}) = storage.forward.t
times(storage::Solved) = [time_at(storage, i) for i ∈ 1:step_count(storage)]
times(storage::Sampled) = storage.times
times(trajectory::Trajectory) = times(trajectory.storage)

"""
    states(trajectory)

The [`BinaryState`](@ref) of each step of a trajectory, as one vector.

For a trajectory that an evolution in one direction returned, this is the solver's own
vector of states, and not a copy; for one in both directions, it is a new vector, as for
[`times`](@ref).
"""
function states end
states(storage::Solved{<:Any,Nothing}) = storage.forward.u
states(storage::Solved) = [state_at(storage, i) for i ∈ 1:step_count(storage)]
states(storage::Sampled) = storage.states
states(trajectory::Trajectory) = states(trajectory.storage)

# The state and the time of step `i`, without making the vector of every step.
function state_at(storage::Solved, i)
    solution, j = solution_index(storage, i)
    return solution.u[j]
end
state_at(storage::Sampled, i) = storage.states[i]
function time_at(storage::Solved, i)
    solution, j = solution_index(storage, i)
    return solution.t[j]
end

"""
    terminated_by(trajectory)

The name of the condition that ended each direction of the evolution that returned
`trajectory`, as a named tuple, such as `(forward = :Ωₗ,)` or
`(backward = :Ωₑ, forward = :Ωₗ)`.

A name is one of those of [`termination`](@ref), such as `:v̇` or `:χ₁deficit`, or that of a
condition of the evolution itself: `:Ωₗ`, where the binary reached the latest frequency;
`:Ωₑ`, where it reached the earliest frequency going backward; `:dtmin`, where a step was as
short as the solver can take; `:nonfinite`, where a number of the state, or of its rate of
change, was no longer finite; and `:tspan`, where the evolution reached the end of its span
of time.  The numbers of a step that ends an evolution by `:dtmin` or `:nonfinite` can't be
trusted, so the trajectory ends with the step before it.  Where the solver stopped by
itself, the name is that of its return code, such as `:MaxIters`, or `:Terminated`, where a
callback of the caller's ended the evolution.  A set of steps that is selected from a
trajectory or made from data does not have this record.

A spin that reaches 1, as that of a nearly extremal black hole may backward in time, ends an
evolution by `:χ₁deficit` or `:χ₂deficit`, by `:dtmin`, or by `:nonfinite`.  The rates of
absorption aren't defined for a spin above 1, so the steps of the solver may become too
small, or a rate may no longer be finite, before a step reaches 1.
"""
function terminated_by end
function terminated_by(trajectory::Trajectory)
    ended = trajectory.storage.terminated_by
    ended === nothing && throw(
        ArgumentError(
            "\nA set of steps that is selected from a trajectory or made\n" *
            "from data does not record the condition that ended an\n" *
            "evolution.\n" *
            "See the docstring of `terminated_by`.",
        ),
    )
    return ended
end

"""
    ODESolution(trajectory)
    ODESolution(trajectory, direction)

The solver's own output of the evolution that returned `trajectory`, untouched, for
whatever else the solver's tools do with it.  A set of steps does not have one.

An evolution in both directions has two outputs, and `direction`, `:forward` or
`:backward`, chooses one; the first form is then refused.
"""
function SciMLBase.ODESolution(trajectory::Trajectory{<:Solved{<:Any,Nothing}})
    return trajectory.storage.forward
end
function SciMLBase.ODESolution(::Trajectory{<:Solved})
    return throw(
        ArgumentError(
            "\nAn evolution in both directions has two solutions, so the\n" *
            "direction must be given, as in\n" *
            "`ODESolution(trajectory, :backward)` and\n" *
            "`ODESolution(trajectory, :forward)`.\n" *
            "See the docstring of `ODESolution`.",
        ),
    )
end
function SciMLBase.ODESolution(trajectory::Trajectory{<:Solved}, direction::Symbol)
    storage = trajectory.storage
    direction === :forward && return storage.forward
    direction === :backward && storage.backward !== nothing && return storage.backward
    return throw(
        ArgumentError(
            "\nThe direction of a solution is `:forward`, or `:backward`\n" *
            "for an evolution that was also solved backward in time.\n" *
            "Got `$direction`.\n" *
            "See the docstring of `ODESolution`.",
        ),
    )
end

scheme(trajectory::Trajectory) = trajectory.scheme
approximation(trajectory::Trajectory) = approximation(scheme(trajectory))

Base.size(trajectory::Trajectory) = (step_count(trajectory.storage),)
Base.IndexStyle(::Type{<:Trajectory}) = IndexLinear()

function Base.getindex(trajectory::Trajectory{<:Any,B}, i::Int) where {B}
    return B(state_at(trajectory.storage, i), trajectory.parameters)
end
function Base.getindex(trajectory::Trajectory, steps::Union{Colon,AbstractVector})
    storage = Sampled(times(trajectory)[steps], states(trajectory)[steps])
    return Trajectory(scheme(trajectory), trajectory.parameters, storage)
end

# The state at the time `t`: the dense output of the solution that covers it, from the first
# step through the last, or the step of a set of steps at one of its own times.
function at_time(storage::Solved, t)
    t₀, tₑ = time_at(storage, 1), time_at(storage, step_count(storage))
    t₀ ≤ t ≤ tₑ || throw(
        ArgumentError(
            "\nThe solver's dense output covers the times from the first\n" *
            "step of an evolution through the last, so the trajectory\n" *
            "cannot be evaluated at any other time.\n" *
            "Got `t = $t`, where the steps run from `$t₀` to `$tₑ`.\n" *
            "See the docstring of `Trajectory`.",
        ),
    )
    backward = storage.backward
    backward === nothing || t ≥ first(backward.prob.tspan) || return backward(t)
    return storage.forward(t)
end
function at_time(storage::Sampled, t)
    i = findfirst(==(t), storage.times)
    i === nothing && throw(
        ArgumentError(
            "\nA trajectory that stores a set of steps does not have\n" *
            "the solver's dense output, so it can be evaluated only at\n" *
            "the times of its steps.\n" *
            "Got `t = $t`.\n" *
            "See the docstring of `Trajectory`.",
        ),
    )
    return storage.states[i]
end

function (trajectory::Trajectory{<:Any,B})(t::Real) where {B}
    return B(at_time(trajectory.storage, t), trajectory.parameters)
end
function (trajectory::Trajectory)(chosen::AbstractVector{<:Real})
    storage = Sampled(collect(chosen), [at_time(trajectory.storage, t) for t ∈ chosen])
    return Trajectory(scheme(trajectory), trajectory.parameters, storage)
end

# A quantity at each step, under the approximation of the trajectory.
function (q::Quantity)(trajectory::Trajectory)
    return [q(binary, approximation(trajectory)) for binary ∈ trajectory]
end
