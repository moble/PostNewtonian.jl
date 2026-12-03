# The co-orbital frame follows the binary's components.

"""
    coorbital_waveform(trajectory; times, family, ℓₘᵢₙ, ℓₘₐₓ)

The modes of the binary along `trajectory` in the co-orbital frame, as a `Waveform`.

The modes are evaluated at `times`, which are the steps of the trajectory by default.
`family` is the family of modes: the strain `h` by default, or the Moreschi supermomentum
`Ψ_M`.  The approximation is the one that the trajectory retains, and the modes are
truncated at the [`order`](@ref) that it gives for their family.  See
[`inertial_waveform`](@ref) for the same modes in the inertial frame.
"""
function coorbital_waveform end
