# `Waveform`, the container of the modes of a family at chosen times.

"""
    Waveform(trajectory, modes, family, ℓₘᵢₙ, ℓₘₐₓ, frame)

The modes of one family of a binary at chosen times, with the trajectory of the binary at
those times.

Users will generally want to create a waveform by calling [`coorbital_waveform`](@ref) or
[`inertial_waveform`](@ref) rather than calling this constructor directly.

`modes` is a `Matrix` of complex numbers with a column for each time, so the modes of one
time are adjacent in memory.  Each column has the modes from `ℓₘᵢₙ` through `ℓₘₐₓ` in the
order of [`mode_weights!`](@ref).  `trajectory` stores a set of steps, [`Sampled`](@ref),
with one step for each column, and its approximation is that of the modes.  `family` is the
family of the modes, such as the strain `h`, and `frame` is `:coorbital`, the one frame that
is written so far.

  - [`times`](@ref) and [`trajectory`](@ref) give the times and the trajectory at those
    times, and [`scheme`](@ref) and [`approximation`](@ref) are those of the trajectory.
  - [`spin_weight`](@ref)`(waveform)` is the spin weight of the family.
  - `waveform[ℓ, m]` is the mode `(ℓ, m)` at each time, as a vector.
  - A quantity `q` gives its value at each time as `q(waveform)`, which is
    `q(trajectory(waveform))`, so the trajectory is not interpolated a second time.
"""
struct Waveform{Tr<:Trajectory{<:Sampled},T,F}
    trajectory::Tr
    modes::Matrix{Complex{T}}
    family::F
    ℓₘᵢₙ::Int
    ℓₘₐₓ::Int
    frame::Symbol
    function Waveform(
        trajectory::Tr, modes::Matrix{Complex{T}}, family::F, ℓₘᵢₙ, ℓₘₐₓ, frame
    ) where {Tr<:Trajectory{<:Sampled},T,F}
        size(modes) == (mode_count(ℓₘᵢₙ, ℓₘₐₓ), length(trajectory)) || throw(
            ArgumentError(
                "\nA waveform needs a row of `modes` for each mode from\n" *
                "`ℓₘᵢₙ` through `ℓₘₐₓ`, and a column for each step of\n" *
                "its trajectory.\n" *
                "Got `size(modes) = $(size(modes))` and `$(length(trajectory))` " *
                "steps, with `ℓₘᵢₙ = $ℓₘᵢₙ` and `ℓₘₐₓ = $ℓₘₐₓ`.\n" *
                "See the docstring of `Waveform`.",
            ),
        )
        frame === :coorbital || throw(
            ArgumentError(
                "\nThe frame of a waveform is `:coorbital`, the one frame\n" *
                "that is written so far.\n" *
                "Got `frame = $(repr(frame))`.\n" *
                "See the docstring of `Waveform`.",
            ),
        )
        return new{Tr,T,F}(trajectory, modes, family, ℓₘᵢₙ, ℓₘₐₓ, frame)
    end
end

numbertype(::Type{<:Waveform{<:Any,T}}) where {T} = numbertype(T)

"""
    trajectory(waveform)

The trajectory of the binary at the times of a waveform, one step for each time.
"""
function trajectory end
trajectory(waveform::Waveform) = waveform.trajectory

times(waveform::Waveform) = times(trajectory(waveform))
scheme(waveform::Waveform) = scheme(trajectory(waveform))
approximation(waveform::Waveform) = approximation(trajectory(waveform))
spin_weight(waveform::Waveform) = spin_weight(waveform.family)

function Base.getindex(waveform::Waveform, ℓ::Integer, m::Integer)
    (; ℓₘᵢₙ, ℓₘₐₓ) = waveform
    ℓₘᵢₙ ≤ ℓ ≤ ℓₘₐₓ && abs(m) ≤ ℓ || throw(
        ArgumentError(
            "\nA waveform stores the modes `(ℓ, m)` with `|m| ≤ ℓ`, from\n" *
            "`ℓₘᵢₙ` through `ℓₘₐₓ`.\n" *
            "Got `(ℓ, m) = ($ℓ, $m)`, with `ℓₘᵢₙ = $ℓₘᵢₙ` and `ℓₘₐₓ = $ℓₘₐₓ`.\n" *
            "See the docstring of `Waveform`.",
        ),
    )
    return waveform.modes[mode_index(ℓₘᵢₙ, ℓ, m), :]
end

# A quantity at each time of a waveform is the quantity on its trajectory.
(q::Quantity)(waveform::Waveform) = q(trajectory(waveform))
