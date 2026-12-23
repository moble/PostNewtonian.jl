# `ℱ`, the energy flux.

import PostNewtonian: Blanchet2024, MarsatEtAl2013, BoheEtAl2015, Marsat2014, Fujita2012
import PostNewtonian: VinesEtAl2011, 𝐌, 𝐋, 𝐓

"""
    ℱ(binary, approximation)
    gw_energy_flux(binary, approximation)

The energy flux of a binary on a quasicircular orbit: the power that it emits in
gravitational waves.

It is one series, counted from the Newtonian flux `(32/5) ν² x⁵ c⁵ / G`, and the sum of the
series of six papers, in this order:

  - the terms without spins through 4.5PN, from Eq. (483) of [Blanchet2024](@citet);
  - the spin–orbit terms from 1.5PN through 4PN, from Eq. (4.9) of
    [MarsatEtAl2013](@citet);
  - the spin–spin terms at 2PN and 3PN, from Eq. (4.14) of [BoheEtAl2015](@citet);
  - the terms cubic in the spins at 3.5PN, from Eq. (6.18) of [Marsat2014](@citet);
  - the terms of a test mass from 5PN through 6PN, from Appendix A of
    [Fujita2012](@citet);
  - the tidal terms of both bodies at 5PN and 6PN, from Eq. (3.7) of
    [VinesEtAl2011](@citet), which gives the rate of change of the energy, the negative of
    the flux, so its terms are subtracted.

The terms of Bohé et al. (2015) and of Marsat (2014) are for spins along `ℓ̂`, and they are
evaluated on [`aligned`](@ref)`(binary)`.  Beyond 4.5PN, the terms without spins are known
only in the limit of a test mass, and Fujita's series continues to 22PN, but the terms are
taken only through 6PN, as far as the energy [`ℰ`](@ref) is known.

The orders through which the series is complete are declared with
[`complete_order`](@ref).  Without spins it is 4.5PN, since beyond that only the terms of a
test mass are known.  With spins along `ℓ̂` it is 3PN, because the spin–spin terms of the
tail at 3.5PN are missing.  With spins in other directions it is 1.5PN, because the terms
quadratic in the components of the spins across `ℓ̂`, which begin at 2PN, are not in any of
the reference modules.  The energy that the horizons of black holes absorb is not part of
`ℱ`.
"""
@pn_expression ℱ, gw_energy_flux = @pn_expansion(
    Blanchet2024.ℱ +
    MarsatEtAl2013.ℱₛ +
    BoheEtAl2015.ℱₛₛ(aligned(binary)) +
    terms(Marsat2014.ℱ(aligned(binary)), 7 / 2, 7 / 2) +
    terms(Fujita2012.Ė, 5, 6) - terms(VinesEtAl2011.Ė₁₂, 5, 6)
)
complete_order(::typeof(ℱ), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 9 / 2
complete_order(::typeof(ℱ), ::Type{<:AlignedSpins}, ::Type{<:NoneccentricOrbit}) = 3
complete_order(::typeof(ℱ), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 3 / 2
dimension(::typeof(ℱ)) = 𝐌 * 𝐋^2 / 𝐓^3
