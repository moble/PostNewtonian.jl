# `Trajectory`: a vector of binaries with their times, the scheme, and the approximation.

"""
    times(trajectory)
    times(waveform)

The time of each step of a trajectory, or of each sample of a waveform.
"""
function times end

"""
    states(trajectory)

The [`BinaryState`](@ref) of each step of a trajectory, as one vector.
"""
function states end

"""
    terminated_by(trajectory)

The name of the condition that ended each direction of an evolution.  It is one of the names
of [`termination`](@ref), or the name of a condition of the evolution itself, such as `:Ωₗ`
where the evolution reached the latest frequency that was asked for.
"""
function terminated_by end
