# `ℰ`, the binding energy, and `ℰ′`, its derivative with respect to `v`, which is made with
# `Derivative`.

import PostNewtonian: Blanchet2013, BoheEtAl2012, BoheEtAl2015, Marsat2014
import PostNewtonian: BiniDamour2013b, VinesEtAl2011, Derivative, v, 𝐌, 𝐋, 𝐓

"""
    ℰ(binary, approximation)
    binding_energy(binary, approximation)

The binding energy of a binary on a quasicircular orbit: its conserved energy minus the rest
masses of the bodies.

It is one series, counted from the Newtonian energy `-μ x c² / 2`, and the sum of the
series of six papers, in this order:

  - the terms without spins through 3PN, from Eq. (232) of [Blanchet2013](@citet);
  - the spin–orbit terms at 1.5PN, 2.5PN, and 3.5PN, from Eq. (4.6) of
    [BoheEtAl2012](@citet);
  - the spin–spin terms at 2PN and 3PN, from Eq. (3.33) of [BoheEtAl2015](@citet);
  - the terms cubic in the spins at 3.5PN, from Eq. (6.16) of [Marsat2014](@citet);
  - the terms without spins from 4PN through 6PN, from Eq. (6) of
    [BiniDamour2013b](@citet);
  - the tidal terms of both bodies at 5PN and 6PN, from Eq. (2.11) of
    [VinesEtAl2011](@citet).

The terms of Bohé et al. (2015) and of Marsat (2014) are for spins along `ℓ̂`, and they are
evaluated on [`aligned`](@ref)`(binary)`, so for spins in other directions they use the
components of the spins along `ℓ̂`.  At 5PN, 5.5PN, and 6PN, Bini and Damour leave four
functions open, which take the package's defaults in the everyday
[`PNApproximation`](@ref PNApproximation(::NamedTuple, ::Pair...)).  The default of
`a₆ᶜ¹` is not settled, and that of `a₇ᶜ¹` is zero, because it has not been computed, so
the 6PN term is incomplete.

The orders through which the series is complete are declared with
[`complete_order`](@ref).  Without spins it is 4.5PN, because [Trestini2025](@citet) showed
that the energy that enters the balance of energy has, as a function of the package's `x`,
the form of the conservative energy through 4.5PN, and whether that holds at 5PN is not
known.  With spins along `ℓ̂` it is 3.5PN, because the spin–spin terms at 4PN are missing.
With spins in other directions it is 1.5PN, because the terms quadratic in the components
of the spins across `ℓ̂`, which begin at 2PN, are not in any of the reference modules.

Its derivative with respect to [`v`](@ref) is [`ℰ′`](@ref).
"""
@pn_expression ℰ, binding_energy = @pn_expansion(
    Blanchet2013.E +
        terms(BoheEtAl2012.E, (3 / 2, 5 / 2, 7 / 2)) +
        BoheEtAl2015.Eₛₛ(aligned(binary)) +
        terms(Marsat2014.E(aligned(binary)), 7 / 2, 7 / 2) +
        terms(BiniDamour2013b.E_B, 4, 6) +
        terms(VinesEtAl2011.E₁₂, 5, 6)
)
complete_order(::typeof(ℰ), ::Type{<:NoSpins}, ::Type{<:NoneccentricOrbit}) = 9 / 2
complete_order(::typeof(ℰ), ::Type{<:AlignedSpins}, ::Type{<:NoneccentricOrbit}) = 7 / 2
complete_order(::typeof(ℰ), ::Type{<:GenericSpins}, ::Type{<:NoneccentricOrbit}) = 3 / 2
dimension(::typeof(ℰ)) = 𝐌 * 𝐋^2 / 𝐓^2

"""
    ℰ′(binary, approximation)
    binding_energy_deriv(binary, approximation)

The derivative of the binding energy [`ℰ`](@ref) with respect to [`v`](@ref), with the
other numbers that the state stores held fixed.

It is a [`Derivative`](@ref), taken with dual numbers from one evaluation of `ℰ`.  Its
series is the series of `ℰ` with each coefficient differentiated, and it is complete
through the same orders as that of `ℰ`.
"""
@pn_expression ℰ′, binding_energy_deriv = Derivative(ℰ, v)
