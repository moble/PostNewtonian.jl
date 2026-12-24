# `Trajectory`: a vector of binaries with their times, the scheme, and the approximation.

"""
    Solved(solution, terminated_by)

What a [`Trajectory`](@ref) stores when it is the output of a forward evolution with the
solver's dense output: the solver's `ODESolution`, untouched, and the name of the condition
that ended the evolution.

Its steps are those that the solver took, and it can be evaluated at any time from the
first through the last by the solver's dense output.
"""
struct Solved{S}
    solution::S
    terminated_by::Symbol
end

"""
    Sampled(times, states)
    Sampled(times, states, terminated_by)

What a [`Trajectory`](@ref) stores when it is a set of steps: the time of each step in one
vector, the [`BinaryState`](@ref) of each step in another, and the name of the condition
that ended the evolution that returned it, or `nothing`.

An evolution returns a set of steps when it is given a keyword such as `saveat` or
`dense = false`, as described in the docstring of [`orbital_evolution`](@ref).  A set of
steps that is selected from a trajectory or made from data does not have the name.  It does
not have the solver's dense output, so it can be evaluated only at the times of its steps.
"""
struct Sampled{T,S<:BinaryState}
    times::Vector{T}
    states::Vector{S}
    terminated_by::Union{Nothing,Symbol}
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
    evolution and the solver's own output.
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
        B = Binary{eltype(states(storage)),P}
        return new{typeof(storage),B,Sch,P}(scheme, parameters, storage)
    end
end

"""
    times(trajectory)
    times(waveform)

The time of each step of a trajectory, or of each sample of a waveform.

For a trajectory that an evolution returned, this is the solver's own vector of times, and
not a copy.
"""
function times end
times(storage::Solved) = storage.solution.t
times(storage::Sampled) = storage.times
times(trajectory::Trajectory) = times(trajectory.storage)

"""
    states(trajectory)

The [`BinaryState`](@ref) of each step of a trajectory, as one vector.

For a trajectory that an evolution returned, this is the solver's own vector of states, and
not a copy.
"""
function states end
states(storage::Solved) = storage.solution.u
states(storage::Sampled) = storage.states
states(trajectory::Trajectory) = states(trajectory.storage)

"""
    terminated_by(trajectory)

The name of the condition that ended each direction of the evolution that returned
`trajectory`, as a named tuple, such as `(forward = :Ωₗ,)`.

A name is one of those of [`termination`](@ref), such as `:v̇` or `:χ₁`, or that of a
condition of the evolution itself: `:Ωₗ`, where the binary reached the latest frequency;
`:dtmin`, where a step was at most the smallest step of the solver; `:nonfinite`, where a
number of the state, or of its rate of change, was no longer finite; and `:tspan`, where the
evolution reached the end of its span of time.  Where the solver stopped by itself, the name
is that of its return code, such as `:MaxIters`, or `:Terminated`, where a callback of the
caller's ended the evolution.  An evolution runs only forward so far, and a set of steps
that is selected from a trajectory or made from data does not have this record.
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
    return (; forward=ended)
end

"""
    ODESolution(trajectory)

The solver's own output of the evolution that returned `trajectory`, untouched, for
whatever else the solver's tools do with it.  A set of steps does not have one.
"""
SciMLBase.ODESolution(trajectory::Trajectory{<:Solved}) = trajectory.storage.solution

scheme(trajectory::Trajectory) = trajectory.scheme
approximation(trajectory::Trajectory) = approximation(scheme(trajectory))

Base.size(trajectory::Trajectory) = size(times(trajectory))
Base.IndexStyle(::Type{<:Trajectory}) = IndexLinear()

function Base.getindex(trajectory::Trajectory{<:Any,B}, i::Int) where {B}
    return B(states(trajectory)[i], trajectory.parameters)
end
function Base.getindex(trajectory::Trajectory, steps::Union{Colon,AbstractVector})
    storage = Sampled(times(trajectory)[steps], states(trajectory)[steps])
    return Trajectory(scheme(trajectory), trajectory.parameters, storage)
end

# The state at the time `t`: the solver's dense output from the first step through the last,
# or the step of a set of steps at one of its own times.
function at_time(storage::Solved, t)
    t₀, tₑ = first(times(storage)), last(times(storage))
    t₀ ≤ t ≤ tₑ || throw(
        ArgumentError(
            "\nThe solver's dense output covers the times from the first\n" *
            "step of an evolution through the last, so the trajectory\n" *
            "cannot be evaluated at any other time.\n" *
            "Got `t = $t`, where the steps run from `$t₀` to `$tₑ`.\n" *
            "See the docstring of `Trajectory`.",
        ),
    )
    return storage.solution(t)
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
