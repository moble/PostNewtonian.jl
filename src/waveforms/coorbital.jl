# The co-orbital frame follows the binary's components.

"""
    coorbital_waveform(trajectory; times, family=h, ℓₘᵢₙ=2, ℓₘₐₓ=8)

The modes of the binary along `trajectory` in the co-orbital frame, as a
[`Waveform`](@ref).

The modes are evaluated at `times`, which are the steps of the trajectory by default.
`family` is the family of modes: the strain [`h`](@ref) by default, or the Moreschi
supermomentum `Ψ_M`, which is not written yet.  The approximation is that of the
trajectory, and the modes are truncated at the [`order`](@ref) that it gives for their
family.  In `Float64`, the modes of the strain can be computed through `ℓₘₐₓ = 84`, as the
docstring of `h` explains.  See [`inertial_waveform`](@ref) for the same modes in the
inertial frame.
"""
function coorbital_waveform(trajectory::Trajectory; times=nothing, family=h, ℓₘᵢₙ=2, ℓₘₐₓ=8)
    steps = times === nothing ? trajectory[:] : trajectory(times)
    modes = Matrix{Complex{numbertype(steps)}}(undef, mode_count(ℓₘᵢₙ, ℓₘₐₓ), length(steps))
    for (j, binary) ∈ enumerate(steps)
        mode_weights!(view(modes, :, j), family, binary, approximation(steps); ℓₘᵢₙ, ℓₘₐₓ)
    end
    return Waveform(steps, modes, family, ℓₘᵢₙ, ℓₘₐₓ, :coorbital)
end
