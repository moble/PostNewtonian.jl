# `ℱ`, the energy flux.

import PostNewtonian: Blanchet2024, MarsatEtAl2013, 𝐌, 𝐋, 𝐓

"""
    ℱ(binary, approximation)
    gw_energy_flux(binary, approximation)

The energy flux of a binary on a quasicircular orbit: the power that it emits in
gravitational waves.

For now it is the sum of two series, each counted from the Newtonian flux: the terms that do
not depend on the spins, through 4.5PN, from Eq. (483) of [Blanchet2024](@citet), and the
spin–orbit terms, from 1.5PN through 4PN, from Eq. (4.9) of [MarsatEtAl2013](@citet).  For a
binary without spins the series is complete through 4.5PN.  With spins, the terms quadratic
in the spins, which begin at 2PN, are missing, so the series is complete through 1.5PN.
These orders are declared with [`complete_order`](@ref).  The energy that the horizons of
black holes absorb is not included yet.
"""
@pn_expression ℱ, gw_energy_flux = @pn_expansion(Blanchet2024.ℱ + MarsatEtAl2013.ℱₛ)
complete_order(::typeof(ℱ), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 9 / 2
complete_order(::typeof(ℱ), ::Type{<:AlignedSpins}, ::Type{<:NoneccentricOrbit}) = 3 / 2
dimension(::typeof(ℱ)) = 𝐌 * 𝐋^2 / 𝐓^3
