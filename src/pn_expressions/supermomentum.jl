# `Ψ_M[ℓ, m]`, the modes of the supermomentum.

import PostNewtonian: MitmanEtAl2022, 𝐌

"""
    Ψ_M[ℓ, m](binary, approximation)

The mode `(ℓ, m)` of the Moreschi supermomentum in the co-orbital frame, with `G = c = 1`,
in the unit of the masses.

It is the amplitude of Eq. (46) of [MitmanEtAl2022](@citet), with the two corrections that
are described in the reference module of that paper, and without the phase
``e^{-\\mathrm{i} m Φ}`` that a mode has in an inertial frame.  The (0,0) mode includes the
constant `-√(4π) M`, so it is `-√(4π)` times the Bondi mass.  Appendix A of the paper gives
the series through 3PN without spins and through 2PN with spins, and the modes are complete
through those orders, except that the (10,0) mode, which is nonzero at 3PN by Eq. (B7) of
the paper, is missing, so that mode is complete through 2.5PN.

The series of each mode is truncated at the `waveform` order of the approximation, as the
modes [`h`](@ref) of the strain are; see [`order_name`](@ref).
"""
@pn_expression Ψ_M[ℓ, m] = @pn_expansion(MitmanEtAl2022.𝒜[ℓ, m])
@order_name Ψ_M = :waveform
dimension(::eltype(Ψ_M)) = 𝐌
complete_order(::eltype(Ψ_M), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 3
complete_order(::eltype(Ψ_M), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 2
complete_order(::typeof(Ψ_M[10, 0]), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 5 / 2
